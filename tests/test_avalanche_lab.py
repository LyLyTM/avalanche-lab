import os
import sys
import unittest
from fractions import Fraction

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from avalanche_lab.core import (  # noqa: E402
    REGIMES,
    all_graphs,
    avalanche_sizes,
    betweenness_centrality,
    cascade,
    core_numbers,
    pagerank,
    prototype_adj,
    spearman_sign_rho2,
    table_immunisation,
    table_pair_importance,
    table_participation,
    table_prototypes,
    table_size_distribution,
    table_spearman_landscape,
    table_top1_agreement,
    table_two_seed_synergy,
    table_weighted_cycle,
    PROTOTYPES,
)


class TestCascade(unittest.TestCase):
    def test_absolute_threshold_two_never_spreads_from_single_seed(self):
        # A lone seed gives every neighbour at most one active neighbour.
        for _, adj in all_graphs():
            for rule in (("abs", 2), ("abs", 3)):
                self.assertEqual(avalanche_sizes(adj, rule), [1] * 5)

    def test_abs1_avalanche_is_connected_component(self):
        for _, adj in all_graphs():
            sizes = avalanche_sizes(adj, ("abs", 1))
            for s in range(5):
                final, _, _ = cascade(adj, {s}, ("abs", 1))
                self.assertEqual(len(final), sizes[s])
                for v in final:  # component is closed under neighbours
                    self.assertTrue(adj[v] <= final)

    def test_size_distribution_exact(self):
        dist = table_size_distribution()
        self.assertEqual(dist["abs1"][5], 3640)
        self.assertEqual(dist["abs1"][1], 320)
        self.assertEqual(dist["frac2/3"][5], 5)  # only the 5 labelled 4-stars? see README
        self.assertEqual(sum(dist["frac1/2"].values()), 5120)

    def test_prototypes(self):
        rows = table_prototypes()
        self.assertEqual(rows["star5"]["frac1/2"], [5, 1, 1, 1, 1])
        # Dense graph kills fractional cascade: 1/4 < 1/3.
        self.assertEqual(rows["complete5"]["frac1/3"], [1] * 5)
        self.assertEqual(rows["path5"]["frac1/2"], [5] * 5)
        self.assertEqual(rows["fork5"]["frac1/2"], [1, 5, 1, 2, 2])


class TestCentralities(unittest.TestCase):
    def test_pagerank_sums_to_one_exactly(self):
        for _, adj in all_graphs():
            self.assertEqual(sum(pagerank(adj)), Fraction(1))

    def test_betweenness_path(self):
        adj = prototype_adj(PROTOTYPES["path5"])
        self.assertEqual(betweenness_centrality(adj),
                         [Fraction(0), Fraction(3), Fraction(4),
                          Fraction(3), Fraction(0)])

    def test_core_numbers_match_bruteforce_peeling(self):
        def brute(adj):
            core = [0] * 5
            for k in range(1, 6):
                alive = set(range(5))
                changed = True
                while changed:
                    changed = False
                    for v in list(alive):
                        if len(adj[v] & alive) < k:
                            alive.discard(v)
                            changed = True
                for v in alive:
                    core[v] = k
            return core

        for _, adj in all_graphs():
            self.assertEqual([int(c) for c in core_numbers(adj)], brute(adj))

    def test_spearman_exact(self):
        self.assertEqual(spearman_sign_rho2([1, 2, 3], [10, 20, 30]),
                         (1, Fraction(1)))
        self.assertEqual(spearman_sign_rho2([1, 2, 3], [30, 20, 10]),
                         (-1, Fraction(1)))
        self.assertIsNone(spearman_sign_rho2([1, 1, 1], [1, 2, 3]))


class TestLandscape(unittest.TestCase):
    def test_degree_almost_never_negative(self):
        land = table_spearman_landscape()
        for regime in ("abs1", "frac1/3", "frac1/2"):
            self.assertEqual(land[(regime, "degree")]["negative"], 0)
        self.assertEqual(land[("frac2/3", "degree")]["negative"], 10)
        # Core number is the best low-threshold proxy; betweenness the worst.
        self.assertEqual(land[("frac1/3", "core")]["mean_rho2"], Fraction(17, 18))
        self.assertLess(land[("abs1", "betweenness")]["mean_rho2"],
                        land[("abs1", "degree")]["mean_rho2"])
        # PageRank is negatively correlated on some graphs even at abs1.
        self.assertEqual(land[("abs1", "pagerank")]["negative"], 30)

    def test_top1_degree_always_intersects_until_frac_half(self):
        top = table_top1_agreement()
        for regime in ("abs1", "frac1/3", "frac1/2"):
            self.assertEqual(top[(regime, "degree")]["intersect"], 1024)
        self.assertEqual(top[("frac2/3", "walks")]["intersect"], 834)
        self.assertEqual(top[("frac1/3", "core")]["equal"], 669)

    def test_pair_importance_betweenness_mostly_negative(self):
        pair = table_pair_importance()
        self.assertEqual(pair["pair_size_dist"],
                         {2: 4320, 3: 1920, 4: 1800, 5: 2200})
        self.assertGreater(pair["betweenness"]["negative"],
                           pair["betweenness"]["positive"])
        self.assertEqual(pair["betweenness"]["negative"], 550)

    def test_two_seed_superadditivity(self):
        syn = table_two_seed_synergy()
        self.assertEqual(syn["abs1"]["superadditive"], 0)
        self.assertEqual(syn["abs2"]["superadditive"], 5920)
        self.assertEqual(syn["frac1/2"]["superadditive"], 1850)

    def test_immunisation_paradox(self):
        imm = table_immunisation()
        # Removing the best initiator is worse than removing the degree hub
        # at low thresholds, better at frac2/3.
        self.assertGreater(imm["abs1"]["mean_remaining"]["dynamical_top"],
                           imm["abs1"]["mean_remaining"]["degree_top"])
        self.assertLess(imm["frac2/3"]["mean_remaining"]["dynamical_top"],
                        imm["frac2/3"]["mean_remaining"]["degree_top"])
        self.assertEqual(imm["abs1"]["wins"]["degree_optimal"], 944)

    def test_participation_nonmonotone_in_degree(self):
        part = table_participation()
        self.assertGreater(part["frac1/2"][2], part["frac1/2"][3])
        # At frac2/3 only leaves are ever recruited.
        self.assertEqual(part["frac2/3"][1], Fraction(1, 4))
        for d in (2, 3, 4):
            self.assertEqual(part["frac2/3"][d], Fraction(0))

    def test_weighted_cycle(self):
        w = table_weighted_cycle()
        self.assertEqual(w[4]["dist"], {1: 1215})  # max link weight 3 < 4
        self.assertEqual(w[3]["negative"], 0)
        self.assertEqual(w[2]["negative"], 5)


if __name__ == "__main__":
    unittest.main()
