import sys
import unittest
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import run as study


@unittest.skipUnless(
    study.DEFAULT_ENGINE_DIR.exists(), "DartLab preview checkout is not present"
)
class DartLabRealNetworkTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.engines, cls.hashes = study.load_engines(study.DEFAULT_ENGINE_DIR)
        cls.nodes, cls.edges, cls.dataset = study.load_dataset(study.DEFAULT_DATA)
        cls.n = len(cls.nodes)
        cls.degrees = [0] * cls.n
        for a, b in cls.edges:
            cls.degrees[a] += 1
            cls.degrees[b] += 1
        cls.betweenness = study.brandes_betweenness(cls.n, cls.edges)
        cls.degree_order = sorted(
            range(cls.n), key=lambda i: (-cls.degrees[i], i)
        )
        cls.between_order = sorted(
            range(cls.n),
            key=lambda i: (-cls.betweenness[i], -cls.degrees[i], i),
        )

    def test_dataset_integrity(self):
        self.assertEqual(self.n, 77)
        self.assertEqual(len(self.edges), 254)
        self.assertEqual(
            self.dataset["canonical_edge_list_sha256"],
            "520f6fb1a9beb87f92340dab41f31ea19c209b7c9cdd13eb9057bdabc9991661",
        )
        self.assertEqual(self.nodes[self.degree_order[0]], "Valjean")
        self.assertEqual(self.degrees[self.degree_order[0]], 36)

    def test_engine_hashes(self):
        self.assertEqual(
            self.hashes["regret_matching.py"],
            "9b524cadaf796bfb3c9f306426b9f63a6dfa6e8636b0c7a256b33c2088290465",
        )
        self.assertEqual(
            self.hashes["push_sum.py"],
            "1db48f98867196b4a06b88eddbe13304253e36007993b9267b3d4257e3f9b3f0",
        )

    def test_betweenness_matches_networkx(self):
        try:
            import networkx as nx
        except Exception:
            self.skipTest("networkx not installed")
        graph = nx.les_miserables_graph()
        expected = nx.betweenness_centrality(graph)
        actual = {self.nodes[i]: self.betweenness[i] for i in range(self.n)}
        for name, value in expected.items():
            self.assertAlmostEqual(actual[name], value, places=12)

    def test_connectivity_and_queue_engines(self):
        removals = [
            [],
            [self.degree_order[0]],
            self.degree_order[:7],
            study.random_order(self.n, 0)[:15],
            self.between_order[:8],
        ]
        for removed in removals:
            row = study.metrics_for_removed(
                self.engines,
                self.n,
                self.edges,
                self.degrees,
                1000,
                removed,
            )
            self.assertEqual(
                row["components"],
                len(study.union_find_components(self.n, self.edges, removed)[0]),
            )
            self.assertTrue(row["queue_stable"])

    def test_single_hub_removal(self):
        row = study.metrics_for_removed(
            self.engines,
            self.n,
            self.edges,
            self.degrees,
            1000,
            [self.degree_order[0]],
        )
        self.assertEqual(row["components"], 7)
        self.assertEqual(row["largest_component_size"], 61)
        self.assertGreater(row["push_max_error"], 5.0)
        self.assertTrue(row["queue_stable"])

    def test_protection_game_exact_value(self):
        game = study.build_game(
            self.engines,
            self.n,
            self.edges,
            self.degrees,
            self.betweenness,
        )
        exact = game["exact_support"]
        self.assertIsNotNone(exact)
        self.assertEqual(exact["value"], "827/847")
        self.assertEqual(exact["row_mix"], ["2/11", "9/11"])
        self.assertEqual(exact["column_mix"], ["10/11", "1/11"])
        lower = game["engine"]["lower_value"]
        upper = game["engine"]["upper_value"]
        self.assertLessEqual(lower, 827 / 847)
        self.assertGreaterEqual(upper, 827 / 847)
        self.assertAlmostEqual(game["lp"]["value"], 827 / 847, places=12)
        self.assertAlmostEqual(game["pure"]["best_pure_maxmin"], 75 / 77, places=12)
        self.assertAlmostEqual(game["pure"]["best_pure_minmax"], 76 / 77, places=12)

    def test_regret_cap_errors(self):
        game = study.build_game(
            self.engines,
            self.n,
            self.edges,
            self.degrees,
            self.betweenness,
        )
        errors = game["cap_errors"]
        self.assertIn("Invalid game or iteration count", errors["17_rows"])
        self.assertIn("Expected rectangular matrix", errors["17_columns"])
        self.assertIn("Invalid game or iteration count", errors["17x17"])

    def test_misleading_push_error_pair(self):
        pair = study.misleading_pair(
            self.engines,
            self.n,
            self.edges,
            self.degrees,
            self.betweenness,
            1000,
        )
        self.assertEqual(pair["removed_count"]["random_protect"], 15)
        self.assertEqual(pair["removed_count"]["betweenness_protect"], 15)
        random_row = pair["random_protect"]
        between_row = pair["betweenness_protect"]
        self.assertGreater(random_row["components"], between_row["components"])
        self.assertLess(
            random_row["largest_fraction_original"],
            between_row["largest_fraction_original"],
        )
        self.assertLess(
            random_row["push_max_error"], between_row["push_max_error"]
        )

    def test_denominator_reversal(self):
        degree_curve = study.curve_for_order(
            self.engines,
            self.n,
            self.edges,
            self.degrees,
            1000,
            self.degree_order,
            False,
        )
        first = study.first_crossings(degree_curve)
        self.assertLess(
            first["consensus_fail"]["k"], first["fragment_original"]["k"]
        )
        self.assertLess(
            first["fragment_original"]["k"], first["queue_overload"]["k"]
        )
        self.assertLess(
            first["fragment_survivors"]["k"], first["queue_overload"]["k"]
        )


if __name__ == "__main__":
    unittest.main()
