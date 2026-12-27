"""Ten exact tables for fault-tolerant power domination.

Run: python3 benchmarks/benchmark.py
Standard library only; all counts exact.
"""

import random
import sys
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from faultpds import model as m


def fmt_counter(counter):
    return {str(k): counter[k] for k in sorted(counter, key=str)}


def main():
    t0 = time.time()

    print('== 1. Fort characterisation vs brute-force PMU failure ==')
    for n in range(1, 7):
        checks, mismatches = m.verify_fort_characterisation(n)
        print(f'  n={n}: {checks:,} (graph, set, k) checks, '
              f'{mismatches} mismatches')

    print('== 2. Census: gamma_0 distribution and feasibility ==')
    census6 = None
    for n in range(1, 7):
        stats = m.census(n)
        if n == 6:
            census6 = stats
        feas = {k: stats['feasible'][k] for k in range(4)}
        print(f"  n={n}: {stats['graphs']:,} graphs, "
              f"gamma0={fmt_counter(stats['gamma0'])}, feasible={feas}")

    print('== 3. Price of fault tolerance (census n=6) ==')
    print(f"  gamma1-gamma0: {fmt_counter(census6['gap1'])}")
    print(f"  max gamma1/gamma0: {max(census6['ratio1'])} "
          f"({census6['ratio1'][max(census6['ratio1'])]} graphs)")
    for k in range(3):
        jumps = {j: census6['jumps'][(k, j)] for j in range(1, 6)
                 if census6['jumps'][(k, j)]}
        print(f'  gamma{k + 1}-gamma{k}: {jumps}')
    gap, adj, gammas = census6['max_gap1_example']
    print(f'  largest gap example: adj={adj} gammas={gammas} (a star)')

    print('== 4. Families: gamma_k for k=0..3 ==')
    families = [
        ('path P10', m.path(10)), ('cycle C10', m.cycle(10)),
        ('complete K8', m.complete(8)), ('wheel W8', m.wheel(8)),
        ('star K1,7', m.star(8)), ('K3,5', m.complete_bipartite(3, 5)),
        ('K4,4', m.complete_bipartite(4, 4)), ('Petersen', m.petersen()),
        ('grid 3x3', m.grid(3, 3)), ('cube Q3', m.hypercube(3)),
        ('cube Q4', m.hypercube(4)),
    ]
    for name, adj in families:
        gammas = [m.gamma_bruteforce(adj, k)[0] for k in range(4)]
        counts = [m.gamma_bruteforce(adj, k)[1] for k in range(4)]
        print(f'  {name}: n={len(adj)} gamma={gammas} '
              f'#optima={counts} forts={len(m.forts(adj))} '
              f'distinct N[F]={len(m.fort_neighbourhoods(adj))} '
              f'minimal constraints={len(m.minimal_constraints(adj))}')

    print('== 5. Join census (operands 3+3 and 3+4) ==')
    for n1, n2 in [(3, 3), (3, 4)]:
        rel0, rel1 = Counter(), Counter()
        cond_ok = cond_bad = 0
        for a1 in m.all_graphs(n1):
            for a2 in m.all_graphs(n2):
                adj = m.join(a1, a2)
                g0 = m.gamma_bruteforce(adj, 0)[0]
                g1 = m.gamma_bruteforce(adj, 1)[0]
                rel0[g0] += 1
                rel1[g1] += 1
                cond = any((len(a) - 1 - a[v].bit_count()) <= 1
                           for a in (a1, a2) for v in range(len(a)))
                if (g0 == 1) == cond:
                    cond_ok += 1
                else:
                    cond_bad += 1
        print(f'  join {n1}+{n2}: gamma0={fmt_counter(rel0)} '
              f'gamma1={fmt_counter(rel1)} '
              f'non-neighbour condition ok={cond_ok} bad={cond_bad}')

    print('== 6. Greedy: census-optimal, fails when larger ==')
    print(f"  census n=6 greedy closure k=0 ratios: "
          f"{fmt_counter(census6['greedy0_ratio'])}")
    print(f"  census n=6 greedy multicover k=1 ratios: "
          f"{fmt_counter(census6['greedy1_ratio'])}")
    print(f"  census n=6 worst-tie greedy k=1 ratios: "
          f"{fmt_counter(census6['greedy1_worst_tie_ratio'])}")
    rng = random.Random(7)
    for n, p in [(10, 0.3), (12, 0.25), (14, 0.2), (16, 0.15)]:
        ratios = Counter()
        feasible = 0
        for _ in range(200):
            adj = m.random_graph(n, p, rng)
            size, _, _ = m.gamma_solver(adj, 1)
            if size is None:
                continue
            feasible += 1
            ratios[Fraction(m.greedy_multicover(adj, 1), size)] += 1
        print(f'  random n={n} p={p}: feasible {feasible}/200, '
              f'greedy k=1 ratios {fmt_counter(ratios)}')

    print('== 7. Near-optimal robustness (census n=6) ==')
    near = census6['near_optimal']
    total = sum(near.values())
    any_good = sum(c for (a, f), c in near.items() if a)
    frac0 = sum(c for (a, f), c in near.items() if f == 0)
    frac1 = sum(c for (a, f), c in near.items() if f == 1)
    print(f'  feasible k=1 graphs with gamma0+1<=n: {total:,}')
    print(f'  some (gamma0+1)-set is 1-FPDS: {any_good:,} '
          f'({Fraction(any_good, total)}); none: {frac0:,}; '
          f'all of them: {frac1:,}')

    print('== 8. Split graphs (NP-complete even here, per abstract) ==')
    for n in (6, 7):
        tuples = Counter()
        greedy_ratios = Counter()
        count = 0
        for adj in m.split_graphs(n):
            count += 1
            gammas = tuple(
                g if g is not None else -1
                for g in (m.gamma_bruteforce(adj, k)[0] for k in range(4)))
            tuples[gammas] += 1
            if gammas[1] > 0:
                greedy_ratios[Fraction(
                    m.greedy_multicover(adj, 1), gammas[1])] += 1
        print(f'  n={n}: {count:,} split graphs, top gamma tuples '
              f'{tuples.most_common(5)}, greedy k=1 ratios '
              f'{fmt_counter(greedy_ratios)}')

    print('== 9. Domination / zero-forcing gaps (census n=6) ==')
    print(f"  domination - gamma0: {fmt_counter(census6['dom_gap'])}")
    print(f"  zero-forcing - gamma0: {fmt_counter(census6['zf_gap'])}")
    print(f"  P4-free graphs: {census6['p4_free']:,}, top gamma tuples "
          f"{census6['p4_free_gamma'].most_common(5)}")

    print('== 10. Exact solver effort and trees ==')
    rng = random.Random(7)
    for n, p in [(12, 0.25), (14, 0.2), (16, 0.15)]:
        nodes = []
        for _ in range(200):
            adj = m.random_graph(n, p, rng)
            _, nod, _ = m.gamma_solver(adj, 1)
            nodes.append(nod)
        print(f'  random n={n} p={p}: branch-and-bound nodes '
              f'mean {Fraction(sum(nodes), len(nodes))} max {max(nodes)}')
    rng = random.Random(3)
    for n in (12, 16):
        tuples = Counter()
        for _ in range(100):
            adj = m.random_tree(n, rng)
            gammas = tuple(m.gamma_solver(adj, k)[0] for k in range(3))
            tuples[gammas] += 1
        print(f'  random trees n={n}: (gamma0,gamma1,gamma2) top '
              f'{tuples.most_common(5)}')

    print(f'\nTotal: {time.time() - t0:.1f}s')


if __name__ == '__main__':
    main()
