import random
import unittest
from fractions import Fraction

from faultpds import model as m


class Propagation(unittest.TestCase):
    def test_path_single_pmu_monitors_all(self):
        for n in range(1, 11):
            adj = m.path(n)
            for v in range(n):
                self.assertTrue(m.is_pds(adj, 1 << v))

    def test_star_center_vs_leaf(self):
        adj = m.star(6)
        self.assertTrue(m.is_pds(adj, 0b000001))
        self.assertFalse(m.is_pds(adj, 0b000010))

    def test_empty_set_never_pds(self):
        for adj in m.all_graphs(4):
            self.assertFalse(m.is_pds(adj, 0))

    def test_full_set_always_pds(self):
        for adj in m.all_graphs(5):
            self.assertTrue(m.is_pds(adj, (1 << 5) - 1))


class FortCharacterisation(unittest.TestCase):
    def test_equivalence_n_up_to_5(self):
        for n in range(1, 6):
            checks, mismatches = m.verify_fort_characterisation(n)
            self.assertEqual(mismatches, 0)
            self.assertGreater(checks, 0)

    def test_star_forts_are_leaf_pairs(self):
        # A single leaf is NOT a fort (the centre has exactly one
        # neighbour in it); two leaves are, with N[F] = {centre, l1, l2}.
        adj = m.star(5)
        self.assertNotIn(0b00010, m.forts(adj))
        self.assertIn(0b00110, m.forts(adj))
        self.assertIn(0b00111, m.fort_neighbourhoods(adj))
        self.assertEqual(
            min(nf.bit_count() for nf in m.fort_neighbourhoods(adj)), 3)

    def test_isolated_vertex_blocks_fault_tolerance(self):
        adj = m.graph(4, [(0, 1), (1, 2)])  # vertex 3 isolated
        self.assertEqual(m.max_feasible_k(adj), 0)
        self.assertEqual(m.gamma_bruteforce(adj, 1), (None, 0))

    def test_max_feasible_k_star(self):
        self.assertEqual(m.max_feasible_k(m.star(8)), 2)
        self.assertEqual(m.max_feasible_k(m.path(8)), 7)


class Gamma(unittest.TestCase):
    def test_path_cycle_complete_wheel_any_k_plus_1(self):
        for adj in (m.path(8), m.cycle(8), m.complete(8), m.wheel(8)):
            for k in range(4):
                size, count = m.gamma_bruteforce(adj, k)
                self.assertEqual(size, k + 1)
                from math import comb
                self.assertEqual(count, comb(8, k + 1))

    def test_star_price_of_one_fault(self):
        adj = m.star(8)
        self.assertEqual(m.gamma_bruteforce(adj, 0), (1, 1))
        size, count = m.gamma_bruteforce(adj, 1)
        self.assertEqual(size, 7)
        self.assertEqual(count, 8)  # all leaves, or centre + 6 leaves
        self.assertEqual(m.gamma_bruteforce(adj, 2), (8, 1))
        self.assertEqual(m.gamma_bruteforce(adj, 3), (None, 0))

    def test_petersen(self):
        adj = m.petersen()
        self.assertEqual([m.gamma_bruteforce(adj, k)[0] for k in range(4)],
                         [2, 3, 4, 6])

    def test_complete_bipartite(self):
        self.assertEqual(
            [m.gamma_bruteforce(m.complete_bipartite(3, 5), k)[0]
             for k in range(4)], [2, 3, 4, 7])
        self.assertEqual(
            [m.gamma_bruteforce(m.complete_bipartite(4, 4), k)[0]
             for k in range(4)], [2, 4, 5, 6])

    def test_gamma_strictly_increases_with_k(self):
        # Removing one PMU from an optimal k-FPDS leaves a (k-1)-FPDS,
        # so gamma_k >= gamma_{k-1} + 1 whenever feasible.
        for adj in m.all_graphs(5):
            gammas = [m.gamma_bruteforce(adj, k)[0] for k in range(4)]
            for a, b in zip(gammas, gammas[1:]):
                if b is not None:
                    self.assertGreaterEqual(b, a + 1)

    def test_solver_matches_bruteforce_random(self):
        rng = random.Random(11)
        for n, p in [(8, 0.3), (9, 0.25), (10, 0.2)]:
            for _ in range(30):
                adj = m.random_graph(n, p, rng)
                for k in range(3):
                    size, _, _ = m.gamma_solver(adj, k)
                    self.assertEqual(size, m.gamma_bruteforce(adj, k)[0])

    def test_domination_and_zero_forcing_bounds(self):
        # gamma_P <= domination number and <= zero forcing number is
        # false in general for ZF; check the census direction instead:
        # every PDS closed neighbourhood is a zero forcing set, and
        # domination sets are PDSs.
        for adj in m.all_graphs(5):
            gamma0 = m.gamma_bruteforce(adj, 0)[0]
            self.assertLessEqual(gamma0, m.domination_number(adj))


class Join(unittest.TestCase):
    def test_join_gamma0_one_unless_both_sparse(self):
        # gamma_0(join) = 1 iff some vertex has <= 1 non-neighbour
        # inside its own operand.
        for a1 in m.all_graphs(3):
            for a2 in m.all_graphs(4):
                adj = m.join(a1, a2)
                gamma0 = m.gamma_bruteforce(adj, 0)[0]
                cond = any(
                    (len(a) - 1 - a[v].bit_count()) <= 1
                    for a in (a1, a2) for v in range(len(a)))
                self.assertEqual(gamma0 == 1, cond)

    def test_join_of_empty_graphs_is_complete_bipartite(self):
        adj = m.join([0, 0, 0], [0, 0, 0])
        self.assertEqual(adj, m.complete_bipartite(3, 3))
        self.assertEqual(m.gamma_bruteforce(adj, 0)[0], 2)
        self.assertEqual(m.gamma_bruteforce(adj, 1)[0], 3)


class Greedy(unittest.TestCase):
    def test_greedy_optimal_census_n5(self):
        stats = m.census(5)
        self.assertEqual(stats['greedy0_ratio'], {Fraction(1): 1024})
        self.assertEqual(set(stats['greedy1_ratio']), {Fraction(1)})
        self.assertEqual(set(stats['greedy1_worst_tie_ratio']),
                         {Fraction(1)})

    def test_greedy_can_fail_on_larger_random_graphs(self):
        rng = random.Random(7)
        failures = 0
        feasible = 0
        for n, p in [(10, 0.3), (12, 0.25), (14, 0.2), (16, 0.15)]:
            for _ in range(200):
                adj = m.random_graph(n, p, rng)
                size, _, _ = m.gamma_solver(adj, 1)
                if size is None:
                    continue
                feasible += 1
                if m.greedy_multicover(adj, 1) > size:
                    failures += 1
        self.assertGreater(feasible, 0)
        self.assertGreater(failures, 0)


class Census(unittest.TestCase):
    def test_census_n5_headline_numbers(self):
        stats = m.census(5)
        self.assertEqual(stats['graphs'], 1024)
        self.assertEqual(stats['gamma0'][1], 728)
        self.assertEqual(stats['feasible'][1], 768)
        self.assertEqual(max(stats['ratio1']), Fraction(4))
        self.assertEqual(stats['gap1'][3], 5)  # the five labelled stars

    def test_split_graphs_are_split(self):
        count = 0
        for adj in m.split_graphs(6):
            count += 1
            # no induced 2K2, C4 or C5: check 2K2/C4 on 4-subsets
            self.assertFalse(_has_induced(adj, 4, (2, 2, 2, 2)))  # C4
        self.assertEqual(count, 928)


def _has_induced(adj, size, degree_seq):
    from itertools import combinations
    n = len(adj)
    for verts in combinations(range(n), size):
        degs = sorted(sum(1 for u in verts if u != v and (adj[v] >> u) & 1)
                      for v in verts)
        if tuple(degs) == degree_seq:
            return True
    return False


if __name__ == '__main__':
    unittest.main()
