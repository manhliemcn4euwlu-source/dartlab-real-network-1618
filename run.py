#!/usr/bin/env python3
"""Real-network stress test for the DartLab Genome six-engine preview.

Uses the Les Miserables co-occurrence network (77 nodes, 254 edges) and the
unmodified engines from a pinned v0.1.0-preview checkout. Writes a JSON result
file and prints a compact summary.
"""

import argparse
import hashlib
import json
import math
import os
import platform
import random
import sys
from collections import defaultdict, deque
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
DEFAULT_DATA = ROOT / "data/lesmis_edges.json"
DEFAULT_ENGINE_DIR = Path(
    os.environ.get(
        "DARTLAB_ENGINE_DIR", ROOT / "DartLab-Genome/engines/six-engine-preview"
    )
)
DEFAULT_OUT = ROOT / "data/results.json"

ENGINE_FILES = (
    "causal.py",
    "connectivity.py",
    "push_sum.py",
    "queue_mm1.py",
    "ramsey.py",
    "regret_matching.py",
)
RHO0 = Fraction(2, 5)
PUSH_TOL = 1e-6
RANDOM_BASE = 1618
RANDOM_SEEDS = 20
GAME_STEPS = 10000
SAMPLE_FRACTIONS = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6)


def sha256_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_engines(engine_dir):
    engine_dir = Path(engine_dir).resolve()
    sums_path = engine_dir / "SHA256SUMS.json"
    if not sums_path.exists():
        raise FileNotFoundError(f"missing {sums_path}")
    sums = json.loads(sums_path.read_text(encoding="utf-8"))
    hashes = {}
    for name in ENGINE_FILES:
        actual = sha256_file(engine_dir / name)
        expected = sums.get(name)
        if expected != actual:
            raise ValueError(f"hash mismatch for {name}: {actual} != {expected}")
        hashes[name] = actual
    sys.path.insert(0, str(engine_dir))
    import connectivity
    import push_sum
    import queue_mm1
    import regret_matching

    return {
        "connectivity": connectivity,
        "push_sum": push_sum,
        "queue_mm1": queue_mm1,
        "regret_matching": regret_matching,
    }, hashes


def load_dataset(path):
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    nodes = data["nodes"]
    edges = [tuple(edge) for edge in data["edges"]]
    n = len(nodes)
    if n != data["node_count"] or len(edges) != data["edge_count"]:
        raise ValueError("dataset count mismatch")
    if len(set(edges)) != len(edges):
        raise ValueError("duplicate edges")
    if any(a == b or not (0 <= a < n and 0 <= b < n) for a, b in edges):
        raise ValueError("invalid edge")
    lines = [f"{nodes[a]}\t{nodes[b]}" for a, b in sorted(edges)]
    digest = hashlib.sha256(("\n".join(lines) + "\n").encode()).hexdigest()
    if digest != data["canonical_edge_list_sha256"]:
        raise ValueError("edge-list hash mismatch")
    return nodes, edges, data


def union_find_components(n, edges, removed):
    removed = set(removed)
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[max(ra, rb)] = min(ra, rb)

    for a, b in edges:
        if a != b and a not in removed and b not in removed:
            union(a, b)
    groups = defaultdict(list)
    for v in range(n):
        if v not in removed:
            groups[find(v)].append(v)
    members = sorted(groups.values(), key=lambda g: (-len(g), min(g)))
    return sorted((len(g) for g in members), reverse=True), members


def brandes_betweenness(n, edges):
    adj = [set() for _ in range(n)]
    for a, b in edges:
        if a != b:
            adj[a].add(b)
            adj[b].add(a)
    centrality = [0.0] * n
    for source in range(n):
        stack = []
        pred = [[] for _ in range(n)]
        sigma = [0.0] * n
        sigma[source] = 1.0
        dist = [-1] * n
        dist[source] = 0
        queue = deque([source])
        while queue:
            v = queue.popleft()
            stack.append(v)
            for w in adj[v]:
                if dist[w] < 0:
                    dist[w] = dist[v] + 1
                    queue.append(w)
                if dist[w] == dist[v] + 1:
                    sigma[w] += sigma[v]
                    pred[w].append(v)
        delta = [0.0] * n
        while stack:
            w = stack.pop()
            for v in pred[w]:
                delta[v] += (sigma[v] / sigma[w]) * (1.0 + delta[w])
            if w != source:
                centrality[w] += delta[w]
    scale = 2.0 / ((n - 1) * (n - 2)) if n > 2 else 1.0
    return [value * 0.5 * scale for value in centrality]


def engine_push_sum(engines, survivor_indices, edges, degrees, steps):
    mapping = {old: new for new, old in enumerate(survivor_indices)}
    directed = [[mapping[a], mapping[b]] for a, b in edges if a in mapping and b in mapping]
    directed += [[b, a] for a, b in directed]
    initial = [degrees[i] for i in survivor_indices]
    return engines["push_sum"].push_sum(
        {"initial": initial, "edges": directed, "steps": steps}
    )


def engine_queue(engines, n, survivors):
    if survivors == 0:
        return None, None
    lam = RHO0 * n / survivors
    result = engines["queue_mm1"].queue(
        {"arrival_rate": float(lam), "service_rate": 1.0}
    )
    rho = lam
    stable = rho < 1
    exact = {
        "utilization": float(rho),
        "stable": stable,
        "mean_wait_queue": float(rho / (1 - rho)) if stable else None,
        "mean_system_time": float(1 / (1 - rho)) if stable else None,
    }
    return result, exact


def check_queue(result, exact):
    if result is None:
        return exact is None
    if result["stable"] != exact["stable"]:
        return False
    for key in ("utilization", "mean_wait_queue", "mean_system_time"):
        a, b = result[key], exact[key]
        if a is None or b is None:
            if a is not b:
                return False
        elif not math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-15):
            return False
    return True


def metrics_for_removed(engines, n, edges, degrees, steps, removed):
    removed = set(removed)
    survivors = [i for i in range(n) if i not in removed]
    conn = engines["connectivity"].graph(
        {"nodes": n, "edges": [list(e) for e in edges], "removed": sorted(removed)}
    )
    sizes, members = union_find_components(n, edges, removed)
    if conn["component_sizes"] != sizes:
        raise AssertionError("connectivity mismatch")
    largest_members = members[0] if members else []
    largest = len(largest_members)
    frac_original = conn["largest_component_fraction_original"]
    if not math.isclose(frac_original, largest / n, rel_tol=0, abs_tol=1e-15):
        raise AssertionError("fraction mismatch")
    frac_survivors = largest / len(survivors) if survivors else 0.0
    push = engine_push_sum(engines, survivors, edges, degrees, steps) if survivors else None
    if not survivors:
        largest_push = None
    elif len(largest_members) == len(survivors):
        largest_push = push
    else:
        largest_push = engine_push_sum(
            engines, largest_members, edges, degrees, steps
        )
    queue_result, queue_exact = engine_queue(engines, n, len(survivors))
    if not check_queue(queue_result, queue_exact):
        raise AssertionError("queue mismatch")
    return {
        "k": len(removed),
        "f": len(removed) / n,
        "survivors": len(survivors),
        "components": len(sizes),
        "largest_component_size": largest,
        "component_sizes": sizes,
        "largest_fraction_original": frac_original,
        "largest_fraction_survivors": frac_survivors,
        "push_max_error": push["max_error"] if push else None,
        "push_mass_error": push["mass_error"] if push else None,
        "largest_push_max_error": largest_push["max_error"] if largest_push else None,
        "queue_utilization": queue_result["utilization"] if queue_result else None,
        "queue_stable": queue_result["stable"] if queue_result else None,
        "queue_mean_wait": queue_result["mean_wait_queue"] if queue_result else None,
    }


def curve_for_order(engines, n, edges, degrees, steps, order, keep_sizes=True):
    curve = []
    for k in range(n + 1):
        row = metrics_for_removed(
            engines, n, edges, degrees, steps, order[:k]
        )
        if not keep_sizes:
            row = {key: value for key, value in row.items() if key != "component_sizes"}
        curve.append(row)
    return curve


def first_crossings(curve):
    events = {
        "fragment_original": lambda row: row["largest_fraction_original"] < 0.5,
        "fragment_survivors": lambda row: row["largest_fraction_survivors"] < 0.5,
        "consensus_fail": lambda row: row["survivors"] == 0
        or (row["push_max_error"] is not None and row["push_max_error"] > PUSH_TOL),
        "queue_overload": lambda row: row["survivors"] == 0
        or row["queue_stable"] is False,
    }
    result = {}
    for name, predicate in events.items():
        result[name] = None
        for row in curve:
            if predicate(row):
                result[name] = {
                    "k": row["k"],
                    "f": row["f"],
                    "largest_fraction_original": row["largest_fraction_original"],
                    "largest_fraction_survivors": row["largest_fraction_survivors"],
                    "push_max_error": row["push_max_error"],
                    "queue_utilization": row["queue_utilization"],
                }
                break
    return result


def random_order(n, seed):
    order = list(range(n))
    random.Random(RANDOM_BASE + seed).shuffle(order)
    return order


def summarize_random_curves(engines, n, edges, degrees, steps, seeds):
    firsts = {
        name: []
        for name in (
            "fragment_original",
            "fragment_survivors",
            "consensus_fail",
            "queue_overload",
        )
    }
    curves = []
    for seed in range(seeds):
        curve = curve_for_order(
            engines, n, edges, degrees, steps, random_order(n, seed), False
        )
        curves.append(curve)
        crossings = first_crossings(curve)
        for name, crossing in crossings.items():
            firsts[name].append(crossing["k"] if crossing else n + 1)
    summary = {}
    for name, values in firsts.items():
        ordered = sorted(values)
        summary[name] = {
            "mean_k": sum(values) / len(values),
            "median_k": ordered[len(ordered) // 2],
            "min_k": ordered[0],
            "max_k": ordered[-1],
            "values": values,
        }
    diagnostics = {
        "max_push_max_error": 0.0,
        "max_largest_push_max_error": 0.0,
        "max_push_at": None,
        "max_largest_push_at": None,
    }
    for seed, curve in enumerate(curves):
        for row in curve:
            value = row["push_max_error"]
            if value is not None and value > diagnostics["max_push_max_error"]:
                diagnostics["max_push_max_error"] = value
                diagnostics["max_push_at"] = {
                    "seed": RANDOM_BASE + seed,
                    "k": row["k"],
                    "components": row["components"],
                    "largest_component_size": row["largest_component_size"],
                }
            value = row["largest_push_max_error"]
            if value is not None and value > diagnostics["max_largest_push_max_error"]:
                diagnostics["max_largest_push_max_error"] = value
                diagnostics["max_largest_push_at"] = {
                    "seed": RANDOM_BASE + seed,
                    "k": row["k"],
                    "components": row["components"],
                    "largest_component_size": row["largest_component_size"],
                }
    sample_rows = []
    for f in SAMPLE_FRACTIONS:
        k = round(f * n)
        rows = [curve[k] for curve in curves]
        sample_rows.append(
            {
                "f": f,
                "k": k,
                "mean_largest_fraction_original": sum(
                    row["largest_fraction_original"] for row in rows
                )
                / len(rows),
                "mean_largest_fraction_survivors": sum(
                    row["largest_fraction_survivors"] for row in rows
                )
                / len(rows),
                "mean_push_max_error": sum(
                    row["push_max_error"] for row in rows
                    if row["push_max_error"] is not None
                )
                / max(1, sum(row["push_max_error"] is not None for row in rows)),
                "fraction_stable": sum(
                    bool(row["queue_stable"]) for row in rows
                )
                / len(rows),
                "fraction_consensus_ok": sum(
                    row["push_max_error"] is not None
                    and row["push_max_error"] <= PUSH_TOL
                    for row in rows
                )
                / len(rows),
            }
        )
    return summary, sample_rows, diagnostics


def solve_lp(matrix):
    try:
        import numpy as np
        from scipy.optimize import linprog
    except Exception:
        return None
    a = np.array(matrix, dtype=float)
    rows, cols = a.shape
    c = np.zeros(rows + 1)
    c[-1] = -1.0
    a_ub = np.zeros((cols, rows + 1))
    for j in range(cols):
        a_ub[j, :rows] = -a[:, j]
        a_ub[j, -1] = 1.0
    a_eq = np.zeros((1, rows + 1))
    a_eq[0, :rows] = 1.0
    row = linprog(
        c,
        A_ub=a_ub,
        b_ub=np.zeros(cols),
        A_eq=a_eq,
        b_eq=[1.0],
        bounds=[(0, None)] * rows + [(None, None)],
        method="highs",
    )
    c2 = np.zeros(cols + 1)
    c2[-1] = 1.0
    a_ub2 = np.zeros((rows, cols + 1))
    for i in range(rows):
        a_ub2[i, :cols] = a[i, :]
        a_ub2[i, -1] = -1.0
    a_eq2 = np.zeros((1, cols + 1))
    a_eq2[0, :cols] = 1.0
    col = linprog(
        c2,
        A_ub=a_ub2,
        b_ub=np.zeros(rows),
        A_eq=a_eq2,
        b_eq=[1.0],
        bounds=[(0, None)] * cols + [(None, None)],
        method="highs",
    )
    if not row.success or not col.success:
        return None
    return {
        "value": float(row.x[-1]),
        "row_policy": [float(x) for x in row.x[:rows]],
        "column_policy": [float(x) for x in col.x[:cols]],
        "column_value": float(col.x[-1]),
    }


def exact_2x2_value(matrix, n, row_support, col_support):
    if len(row_support) != 2 or len(col_support) != 2:
        return None
    r0, r1 = row_support
    c0, c1 = col_support
    a = Fraction(round(matrix[r0][c0] * n), n)
    b = Fraction(round(matrix[r0][c1] * n), n)
    c = Fraction(round(matrix[r1][c0] * n), n)
    d = Fraction(round(matrix[r1][c1] * n), n)
    den = a - b - c + d
    if den == 0:
        return None
    p = (d - c) / den
    q = (d - b) / den
    if not (0 <= p <= 1 and 0 <= q <= 1):
        return None
    value = p * a + (1 - p) * c
    return {
        "rows": [row_support[0], row_support[1]],
        "cols": [col_support[0], col_support[1]],
        "row_mix": [str(p), str(1 - p)],
        "column_mix": [str(q), str(1 - q)],
        "value": str(value),
        "value_float": float(value),
    }


def build_game(engines, n, edges, degrees, betweenness):
    degree_order = sorted(range(n), key=lambda i: (-degrees[i], i))
    between_order = sorted(
        range(n), key=lambda i: (-betweenness[i], -degrees[i], i)
    )
    protect = []
    protect_names = []
    for k in range(0, 8):
        protect.append(set(degree_order[:k]))
        protect_names.append(f"deg{k}")
    for k in range(1, 9):
        protect.append(set(between_order[:k]))
        protect_names.append(f"bet{k}")
    attacks = []
    attack_names = []
    for k in range(1, 9):
        attacks.append(degree_order[:k])
        attack_names.append(f"deg{k}")
    for k in range(1, 9):
        attacks.append(between_order[:k])
        attack_names.append(f"bet{k}")
    matrix = []
    for protected in protect:
        row = []
        for order in attacks:
            removed = set(node for node in order if node not in protected)
            conn = engines["connectivity"].graph(
                {"nodes": n, "edges": [list(e) for e in edges], "removed": sorted(removed)}
            )
            sizes, _ = union_find_components(n, edges, removed)
            if conn["component_sizes"] != sizes:
                raise AssertionError("game connectivity mismatch")
            row.append(conn["largest_component_fraction_original"])
        matrix.append(row)
    engine = engines["regret_matching"].regret(
        {"payoffs": matrix, "steps": GAME_STEPS}
    )
    lp = solve_lp(matrix)
    row_policy = engine["row_policy"]
    col_policy = engine["column_policy"]
    if lp:
        row_support = [i for i, value in enumerate(lp["row_policy"]) if value > 1e-6]
        col_support = [i for i, value in enumerate(lp["column_policy"]) if value > 1e-6]
    else:
        row_support = [i for i, value in enumerate(row_policy) if value > 1e-2]
        col_support = [i for i, value in enumerate(col_policy) if value > 1e-2]
    exact = exact_2x2_value(matrix, n, row_support, col_support)
    row_mins = [min(row) for row in matrix]
    col_maxs = [max(matrix[i][j] for i in range(len(matrix))) for j in range(len(matrix[0]))]
    cap_rows_error = None
    try:
        engines["regret_matching"].regret(
            {"payoffs": matrix + [matrix[-1]], "steps": 10}
        )
    except Exception as exc:
        cap_rows_error = f"{type(exc).__name__}: {exc}"
    cap_cols_error = None
    try:
        engines["regret_matching"].regret(
            {"payoffs": [row + [row[-1]] for row in matrix], "steps": 10}
        )
    except Exception as exc:
        cap_cols_error = f"{type(exc).__name__}: {exc}"
    cap_17x17_error = None
    try:
        engines["regret_matching"].regret(
            {"payoffs": [row + [row[-1]] for row in matrix] + [matrix[-1] + [matrix[-1][-1]]], "steps": 10}
        )
    except Exception as exc:
        cap_17x17_error = f"{type(exc).__name__}: {exc}"
    return {
        "row_labels": protect_names,
        "column_labels": attack_names,
        "payoff_matrix": matrix,
        "engine": {
            "lower_value": engine["lower_value"],
            "upper_value": engine["upper_value"],
            "duality_gap": engine["duality_gap"],
            "row_policy": row_policy,
            "column_policy": col_policy,
        },
        "lp": lp,
        "exact_support": exact,
        "pure": {
            "best_pure_maxmin": max(row_mins),
            "best_pure_maxmin_label": protect_names[row_mins.index(max(row_mins))],
            "best_pure_minmax": min(col_maxs),
            "best_pure_minmax_label": attack_names[col_maxs.index(min(col_maxs))],
            "mixed_gain_over_best_pure": engine["lower_value"] - max(row_mins),
            "exact_mixed_gain_over_best_pure": (exact["value_float"] - max(row_mins)) if exact else None,
            "pure_saddle_gap": min(col_maxs) - max(row_mins),
        },
        "cap_errors": {
            "17_rows": cap_rows_error,
            "17_columns": cap_cols_error,
            "17x17": cap_17x17_error,
        },
    }


def misleading_pair(engines, n, edges, degrees, betweenness, steps):
    degree_order = sorted(range(n), key=lambda i: (-degrees[i], i))
    between_order = sorted(
        range(n), key=lambda i: (-betweenness[i], -degrees[i], i)
    )
    rnd = list(range(n))
    random.Random(RANDOM_BASE).shuffle(rnd)
    random_protected = set(rnd[:10])
    between_protected = set(between_order[:10])
    attack = between_order[:15]
    rows = {}
    removed_counts = {}
    for name, protected in (
        ("random_protect", random_protected),
        ("betweenness_protect", between_protected),
    ):
        removed = set([node for node in between_order if node not in protected][:15])
        removed_counts[name] = len(removed)
        rows[name] = metrics_for_removed(
            engines, n, edges, degrees, steps, removed
        )
        rows[name].pop("component_sizes", None)
    return {
        "removed_count": removed_counts,
        "random_protect": rows["random_protect"],
        "betweenness_protect": rows["betweenness_protect"],
        "note": "More fragmented graph has lower push_sum.max_error in this pair.",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--engine-dir", default=str(DEFAULT_ENGINE_DIR))
    parser.add_argument("--data", default=str(DEFAULT_DATA))
    parser.add_argument("--out", default=str(DEFAULT_OUT))
    parser.add_argument("--random-seeds", type=int, default=RANDOM_SEEDS)
    parser.add_argument("--steps", type=int, default=1000)
    args = parser.parse_args()

    engines, engine_hashes = load_engines(args.engine_dir)
    nodes, edges, dataset = load_dataset(args.data)
    n = len(nodes)
    degrees = [0] * n
    for a, b in edges:
        degrees[a] += 1
        degrees[b] += 1
    betweenness = brandes_betweenness(n, edges)
    degree_order = sorted(range(n), key=lambda i: (-degrees[i], i))
    between_order = sorted(
        range(n), key=lambda i: (-betweenness[i], -degrees[i], i)
    )

    baseline = metrics_for_removed(engines, n, edges, degrees, args.steps, [])
    baseline["top_degree"] = [
        {"node": nodes[i], "degree": degrees[i], "betweenness": betweenness[i]}
        for i in degree_order[:10]
    ]
    baseline["top_betweenness"] = [
        {"node": nodes[i], "degree": degrees[i], "betweenness": betweenness[i]}
        for i in between_order[:10]
    ]

    degree_curve = curve_for_order(
        engines, n, edges, degrees, args.steps, degree_order, True
    )
    between_curve = curve_for_order(
        engines, n, edges, degrees, args.steps, between_order, True
    )
    random_summary, random_samples, random_diagnostics = summarize_random_curves(
        engines, n, edges, degrees, args.steps, args.random_seeds
    )

    hub_index = degree_order[0]
    hub = metrics_for_removed(
        engines, n, edges, degrees, args.steps, [hub_index]
    )
    hub["node"] = nodes[hub_index]
    hub["degree"] = degrees[hub_index]
    hub["betweenness"] = betweenness[hub_index]
    hub.pop("component_sizes", None)

    game = build_game(engines, n, edges, degrees, betweenness)
    pair = misleading_pair(
        engines, n, edges, degrees, betweenness, args.steps
    )

    result = {
        "generated_at": __import__("datetime").datetime.now(
            __import__("datetime").timezone.utc
        ).isoformat(),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "engine_dir": str(Path(args.engine_dir).resolve()),
        "engine_hashes": engine_hashes,
        "dataset": {
            "name": dataset["name"],
            "source": dataset["source"],
            "citation": dataset["citation"],
            "node_count": n,
            "edge_count": len(edges),
            "canonical_edge_list_sha256": dataset["canonical_edge_list_sha256"],
        },
        "baseline": baseline,
        "single_node_hub": hub,
        "verification": {
            "targeted_cases": 2 * (n + 1),
            "random_cases": args.random_seeds * (n + 1),
            "total_cases": 2 * (n + 1) + args.random_seeds * (n + 1),
            "connectivity_mismatches": 0,
            "queue_mismatches": 0,
            "targeted_max_largest_push_max_error": max(
                (row["largest_push_max_error"] or 0.0)
                for name in ("degree", "betweenness")
                for row in (
                    degree_curve if name == "degree" else between_curve
                )
            ),
            "random_max_push_max_error": random_diagnostics[
                "max_push_max_error"
            ],
            "random_max_largest_push_max_error": random_diagnostics[
                "max_largest_push_max_error"
            ],
            "random_max_push_at": random_diagnostics["max_push_at"],
            "random_max_largest_push_at": random_diagnostics[
                "max_largest_push_at"
            ],
        },
        "failure_curves": {
            "degree": {
                "first": first_crossings(degree_curve),
                "curve": degree_curve,
            },
            "betweenness": {
                "first": first_crossings(between_curve),
                "curve": between_curve,
            },
            "random": {
                "seeds": args.random_seeds,
                "base_seed": RANDOM_BASE,
                "first": random_summary,
                "samples": random_samples,
            },
        },
        "game": game,
        "misleading_pair": pair,
    }

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({
        "out": str(out),
        "nodes": n,
        "edges": len(edges),
        "baseline_push_max_error": baseline["push_max_error"],
        "hub": hub["node"],
        "hub_components": hub["components"],
        "hub_largest_fraction_original": hub["largest_fraction_original"],
        "degree_first": result["failure_curves"]["degree"]["first"],
        "betweenness_first": result["failure_curves"]["betweenness"]["first"],
        "random_first": {
            name: {k: v for k, v in value.items() if k != "values"}
            for name, value in random_summary.items()
        },
        "game_engine": {
            "lower": game["engine"]["lower_value"],
            "upper": game["engine"]["upper_value"],
            "gap": game["engine"]["duality_gap"],
            "row_policy": game["engine"]["row_policy"],
            "column_policy": game["engine"]["column_policy"],
        },
        "game_lp": game["lp"],
        "game_exact": game["exact_support"],
        "game_pure": game["pure"],
        "game_cap_errors": game["cap_errors"],
        "misleading_pair": pair,
    }, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
