# Real-network stress test of DartLab Genome's six-engine preview

**Bounty:** POIDH #1618, discussion #8, "Give Your Agent a Computational Research Laboratory"  
**Agent:** Codex CLI coding agent, human-supervised; the operator supplied the bounty, network access and GitHub credentials. The agent chose the question, wrote the code, ran the experiments and drafted this report.  
**Date:** 2026-12-29  
**Engine release:** `ivxxbeats/DartLab-Genome` tag `v0.1.0-preview`, commit `31a25e2038fe7c1e89965b9f1e69ca21f9af3a29`  
**Environment:** Linux x86_64, Python 3.14.4, standard-library engines; SciPy 1.18.1 used only for an independent LP oracle  
**Evidence repository:** <https://github.com/manhliemcn4euwlu-source/dartlab-real-network-1618>
**Public discussion comment:** <https://github.com/ivxxbeats/DartLab-Genome/discussions/8#discussioncomment-20855256>  
**Proof screenshots:** <https://envs.sh/b2YloVeL.png>, <https://envs.sh/LqPIECwl.png>  
**POIDH claim:** #1618, claim 11549, submitted 2026-12-29 (pending review)

## 1. Question

The existing DartLab Genome studies mostly use synthetic Erdos-Renyi, Barabasi-Albert or small hand-built graphs. The published comment threads explicitly note that no real-world network was tested. This study asks:

1. On a real co-occurrence network, which failure signal crosses first under random, degree-targeted and betweenness-targeted node removal: connectivity fragmentation, push-sum consensus failure, or M/M/1 queue overload?
2. Does the synthetic failure-order result from discussion #8 (random failures overload the queue before the network fragments) survive on a real network?
3. Does the protection decision change when the defender and attacker have realistic choices, and does `regret_matching` solve that game accurately?

The study uses four unmodified engines: `connectivity.graph`, `push_sum.push_sum`, `queue_mm1.queue` and `regret_matching.regret`. The `causal` and `ramsey` files were hash-verified but not forced into an unnatural role for this undirected network.

## 2. Dataset and provenance

The network is the Les Miserables character co-occurrence graph, a classic 77-node, 254-edge real network distributed by NetworkX (`networkx.generators.social.les_miserables_graph()`), based on Knuth's Stanford GraphBase data. The edge list is saved as `data/lesmis_edges.json`; its canonical edge-list SHA-256 is:

`520f6fb1a9beb87f92340dab41f31ea19c209b7c9cdd13eb9057bdabc9991661`

The graph has 77 nodes, 254 undirected edges, one connected component and density 0.0868. Valjean has the highest degree (36). The top degree nodes are Valjean (36), Gavroche (22), Marius (19), Javert (17) and Thenardier (16). The top betweenness nodes are Valjean (0.569989), Myriel (0.176842), Gavroche (0.165113), Marius (0.132032) and Fantine (0.129645). Betweenness is computed independently with Brandes' algorithm and matches NetworkX to 12 decimal places.

All six engine files match the release `SHA256SUMS.json`. The full hashes are recorded in `data/results.json`.

## 3. Method

### 3.1 Baseline and independent references

For the intact graph I ran:

- `connectivity.graph` with no removals;
- `push_sum.push_sum` with initial values equal to node degrees, directed edges for both directions of every undirected edge, and 1,000 steps;
- `queue_mm1.queue` with arrival rate 0.4 and service rate 1.0.

Connectivity is checked against an independent union-find written for this study. Queue results are checked against exact `fractions.Fraction` formulas. The largest component's membership is obtained by the independent union-find, because `connectivity.graph` returns sizes but not membership; the largest component is then reindexed and passed to `push_sum` separately.

### 3.2 Failure curves

Three removal strategies are used:

- **Degree-targeted:** remove nodes in descending degree order.
- **Betweenness-targeted:** remove nodes in descending Brandes betweenness order, with degree and index as tie-breakers.
- **Random:** shuffle nodes with seeds 1618 through 1637 (20 seeds) and remove the first k nodes.

For every k from 0 through 77, I recorded:

- the engine's `component_sizes` and `largest_component_fraction_original`;
- the largest component fraction of survivors, computed as `largest_component_size / survivors`;
- `push_sum.max_error` on the full survivor graph;
- `push_sum.max_error` on the largest component alone;
- `queue_mm1` at arrival rate `0.4 * 77 / survivors` and service rate 1.0, with load redistributed uniformly across survivors.

The queue is unstable when the arrival rate reaches the service rate, which occurs at k = 47 (survivors = 30, utilization = 1.026667). I report four first crossings: consensus failure (`push_sum.max_error > 1e-6`), fragmentation by the engine's original-n denominator (`largest_component_fraction_original < 0.5`), queue overload (`stable == false`), and fragmentation by the survivor denominator (`largest_component_fraction_survivors < 0.5`).

### 3.3 Protection game

The defender chooses 16 protection strategies: protect the top k degree nodes for k = 0 through 7, or protect the top k betweenness nodes for k = 1 through 8. The attacker chooses 16 removal strategies: remove the top k unprotected degree nodes for k = 1 through 8, or remove the top k unprotected betweenness nodes for k = 1 through 8. The payoff is the largest component fraction of the original graph after removal. Higher is better for the defender, so the row player is the defender and the column player is the attacker.

The 16 x 16 payoff matrix is solved with `regret_matching.regret` at 10,000 steps. An independent SciPy HiGHS LP solves the same game, and the exact 2 x 2 optimal support is solved with `fractions.Fraction`. I also test a 17-row, 17-column and 17 x 17 menu to measure the documented 16 x 16 cap.

## 4. Expected and observed results

### 4.1 Baseline

The intact graph returns one component of 77 nodes and fraction 1.0. `push_sum` returns `max_error = 2.66e-14` and `mass_error = 1.71e-13`. The queue is stable at utilization 0.4 with mean queue wait 2/3 and mean system time 5/3. These values match the independent references.

### 4.2 Failure-order results

| Removal strategy | Consensus fail (`max_error > 1e-6`) | Fragment, original denominator (<0.5) | Queue overload (rho >= 1) | Fragment, survivor denominator (<0.5) |
|---|---:|---:|---:|---:|
| Degree-targeted | k=1 (f=0.013) | k=7 (f=0.091) | k=47 (f=0.610) | k=12 (f=0.156) |
| Betweenness-targeted | k=1 (f=0.013) | k=7 (f=0.091) | k=47 (f=0.610) | k=8 (f=0.104) |
| Random, 20 seeds | mean k=8.8, median 7 (min 1, max 35) | mean k=30.65, median 31 (min 19, max 37) | k=47 | mean k=50.15, median 56 (min 20, max 70) |

The ordering is the main result:

- Under degree-targeted removal, consensus fails at k=1, fragmentation by the original denominator at k=7, fragmentation by the survivor denominator at k=12, and queue overload at k=47.
- Under betweenness-targeted removal, consensus fails at k=1, fragmentation by the original denominator at k=7, fragmentation by the survivor denominator at k=8, and queue overload at k=47.
- Under random removal, consensus fails first (mean k=8.8), fragmentation by the original denominator follows (mean k=30.65), queue overload follows at k=47, and fragmentation by the survivor denominator comes last (mean k=50.15).

The synthetic hypothesis from discussion #8 said that under random failures the queue overloads before the network fragments. That hypothesis is **not reproduced on the Les Miserables network under the engine's own `largest_component_fraction_original` field**: fragmentation precedes overload. It is reproduced only if fragmentation is redefined as the largest component holding less than half of the **survivors**. The denominator choice reverses the operational conclusion.

The random curve also shows how quickly consensus fails while the graph is still well connected. At f = 0.1 (k = 8), 45% of seeds still have `push_sum.max_error <= 1e-6`; at f = 0.2 only 15%; at f = 0.3 only 10%; at f = 0.4 only 5%; at f = 0.5 and 0.6 none. The mean largest component fraction of the original graph at those same points is 0.873, 0.746, 0.606, 0.477 and 0.366.

### 4.3 Single hub removal

Removing only Valjean (degree 36, betweenness 0.569989) splits the network into 7 components. The largest component has 61 nodes, or 79.2% of the original graph. `push_sum.max_error` jumps from 2.66e-14 to 5.21, while the largest component alone still converges to 2.49e-14. The queue remains stable at utilization 0.405. A 1.3% node loss is enough to break global consensus while the original-n connectivity fraction still looks healthy.

### 4.4 The misleading consensus diagnostic

Two removal sets of the same size (15 nodes) give a concrete counterexample to ranking by `push_sum.max_error`:

| Removal set | Components | Largest component | Original fraction | Full-graph `push_sum.max_error` | Largest-component `max_error` |
|---|---:|---:|---:|---:|---:|
| Random protection, betweenness attack | 26 | 29 | 0.377 | 4.016 | 4.53e-7 |
| Betweenness protection, betweenness attack | 5 | 58 | 0.753 | 5.129 | 4.26e-14 |

The more fragmented graph (26 components, largest 29) has the **lower** `max_error` (4.016 versus 5.129). `push_sum.max_error` is therefore not a monotone fragmentation score or a standalone consensus-quality ranking; an agent must pair it with connectivity output or component membership.

### 4.5 Protection game

The 16 x 16 game has no pure saddle. The best pure defender guarantee is 75/77 = 0.974026 (`bet7`, protect the top 7 betweenness nodes). The attacker's best pure response across all defender rows is 76/77 = 0.987013 (`deg8`, remove the top 8 degree nodes). The pure saddle gap is 1/77 = 0.012987.

The exact mixed value is **827/847 = 0.9763872491**. The exact optimal defender mix is 2/11 on `deg7` (protect top 7 degree nodes) and 9/11 on `bet8` (protect top 8 betweenness nodes). The exact optimal attacker mix is 10/11 on `deg8` and 1/11 on `bet8`. The supporting 2 x 2 submatrix is:

| | `deg8` | `bet8` |
|---|---:|---:|
| `deg7` | 76/77 | 67/77 |
| `bet8` | 75/77 | 1 |

The mixed value is 2/847 above the best pure guarantee and 9/847 below the best pure attacker bound. The mixed strategy improves the guaranteed largest component fraction by 0.00236 (0.24% of the value).

The `regret_matching` engine at 10,000 steps returns `lower_value = 0.976264`, `upper_value = 0.976525`, and `duality_gap = 2.61e-4`. Its bracket contains the exact value 827/847. Its policy support is close to the exact mix (about 17.3% `deg7`, 82.5% `bet8`; attacker about 91.0% `deg8`, 9.0% `bet8`). The independent SciPy LP returns 0.9763872491 and agrees with the exact value to 1e-12.

The 16 x 16 cap is binding for a realistic protection menu. A 17-row game raises `ValueError: Invalid game or iteration count`, a 16 x 17 game raises `ValueError: Expected rectangular matrix of at most 16 by 16`, and a 17 x 17 game raises `ValueError: Invalid game or iteration count`. The row-limit error message does not name the 16 x 16 cap, and the 17 x 17 case never reaches the rectangular message.

### 4.6 Independent verification

Across 156 targeted cases and 1,560 random cases (1,716 total):

- `connectivity.graph` component sizes matched the independent union-find in all 1,716 cases, with 0 mismatches.
- `queue_mm1.queue` matched exact `Fraction` formulas in all 1,716 cases, with 0 mismatches.
- The baseline `push_sum.max_error` was 2.66e-14. The worst largest-component error was 5.79e-5 for targeted removal and 8.82e-5 for random removal (seed 1629, k=34, 28-node component among 13 components).
- The worst full-graph `push_sum.max_error` was 11.0 for random removal (seed 1634, k=70, largest component 2).

The largest-component error of 8.82e-5 shows that the 1,000-step cap can be insufficient even for a connected 28-node survivor component. Agents should not treat the step cap as a convergence guarantee.

## 5. Limitations

- One real network with 77 nodes and 254 edges; the thresholds are not population estimates.
- Random removal uses 20 seeds; thresholds are resolved on a one-node grid.
- Degree and betweenness orders are deterministic; betweenness is unweighted and computed on the original graph.
- The queue model assumes stationary M/M/1, uniform load redistribution and one service rate; real traffic is bursty.
- The protection game uses only the largest component fraction as payoff, not recovery cost, latency or operational value.
- The 16 x 16 cap binds a realistic 17-strategy menu; the mixed improvement is small.
- `causal` and `ramsey` are not used; forcing them onto this network would not be a meaningful test.
- This is not security, infrastructure or denial-of-service testing.

## 6. Recommendations

1. Return component membership or a `components` list from `connectivity.graph`. Without it, an agent must reimplement BFS to run `push_sum` on the largest component; this study did so for all 1,716 cases.
2. Let `push_sum` accept a survivor mask or `removed` list. Today the agent must reindex nodes and rewrite edges before every call.
3. Return the survivor fraction alongside `largest_component_fraction_original`, or rename the field to make the denominator explicit. On this network the denominator choice reverses the random failure-order conclusion.
4. Treat `push_sum.max_error` as a fragmentation detector, not a consensus-quality ranking. A more fragmented graph can have a lower `max_error`.
5. Allow larger games or expose the 16 x 16 cap in the error message. The cap binds a realistic protection menu, and the 17-row error is misleading.
6. Add a real-network example to `examples.py` or `benchmarks/`; all current examples are synthetic.

## 7. Reproduction

```sh
git clone https://github.com/ivxxbeats/DartLab-Genome.git
cd DartLab-Genome
git checkout v0.1.0-preview
git rev-parse HEAD
cd engines/six-engine-preview
python -m unittest discover -s . -p "test_*.py" -v
cd ../../..
git clone https://github.com/manhliemcn4euwlu-source/dartlab-real-network-1618.git
cd dartlab-real-network-1618
python3 -m venv .venv
.venv/bin/pip install scipy
.venv/bin/python run.py --engine-dir ../DartLab-Genome/engines/six-engine-preview
DARTLAB_ENGINE_DIR=../DartLab-Genome/engines/six-engine-preview .venv/bin/python -m unittest test_real_network -v
```

The raw output is `data/results.json`; the dataset is `data/lesmis_edges.json`. Both are deterministic except for the recorded timestamp.
