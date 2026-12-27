"""Exact small-scale model of fault-tolerant power domination.

A power dominating set (PDS) models PMU placement on a power network:
vertices in the closed neighbourhood of the set start monitored, and a
monitored vertex with exactly one unmonitored neighbour forces that
neighbour to become monitored.  A k-fault-tolerant PDS (k-FPDS) stays a
PDS after any k or fewer of its vertices fail.

A zero-forcing fort is a nonempty set F such that no vertex outside F
has exactly one neighbour in F.  The abstract of arXiv:2612.39908
states that k-FPDSs are exactly the sets containing at least k+1
vertices of every fort neighbourhood N[F] (closed neighbourhood).
This module formalises both sides exactly with bitmasks and checks the
equivalence by census; it does not reproduce the paper's proofs or
algorithms.  Standard library only.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations
import heapq
import random


# ---------------------------------------------------------------- graphs
# A graph is a list `adj` of neighbour bitmasks; vertex v is bit v.

def graph(n, edges):
    adj = [0] * n
    for i, j in edges:
        adj[i] |= 1 << j
        adj[j] |= 1 << i
    return adj


def path(n):
    return graph(n, [(i, i + 1) for i in range(n - 1)])


def cycle(n):
    return graph(n, [(i, (i + 1) % n) for i in range(n)])


def star(n):
    return graph(n, [(0, i) for i in range(1, n)])


def complete(n):
    return graph(n, [(i, j) for i in range(n) for j in range(i + 1, n)])


def complete_bipartite(a, b):
    return graph(a + b, [(i, a + j) for i in range(a) for j in range(b)])


def wheel(n):
    return graph(n, [(0, i) for i in range(1, n)]
                 + [(i, 1 + i % (n - 1)) for i in range(1, n)])


def petersen():
    edges = ([(i, (i + 1) % 5) for i in range(5)]
             + [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
             + [(i, 5 + i) for i in range(5)])
    return graph(10, edges)


def grid(r, c):
    edges = []
    for i in range(r):
        for j in range(c):
            if i + 1 < r:
                edges.append((i * c + j, (i + 1) * c + j))
            if j + 1 < c:
                edges.append((i * c + j, i * c + j + 1))
    return graph(r * c, edges)


def hypercube(d):
    n = 1 << d
    edges = []
    for v in range(n):
        for b in range(d):
            if not (v >> b) & 1:
                edges.append((v, v | (1 << b)))
    return graph(n, edges)


def join(adj1, adj2):
    """Join of two graphs: disjoint union plus every cross edge."""
    n1, n2 = len(adj1), len(adj2)
    adj = [0] * (n1 + n2)
    for i in range(n1):
        adj[i] = adj1[i] | (((1 << n2) - 1) << n1)
    for j in range(n2):
        adj[n1 + j] = (adj2[j] << n1) | ((1 << n1) - 1)
    return adj


def all_graphs(n):
    edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for mask in range(1 << len(edges)):
        yield graph(n, [edges[i] for i in range(len(edges))
                        if (mask >> i) & 1])


def split_graphs(n):
    """All split graphs on a labelled clique+independent partition.

    Yields each distinct adjacency once (a graph may have several split
    partitions; duplicates are removed).
    """
    seen = set()
    for c in range(n + 1):
        clique = list(range(c))
        indep = list(range(c, n))
        base = [(i, j) for i in clique for j in clique if i < j]
        cross = [(i, j) for i in clique for j in indep]
        for mask in range(1 << len(cross)):
            adj = graph(n, base + [cross[i] for i in range(len(cross))
                                   if (mask >> i) & 1])
            key = tuple(adj)
            if key not in seen:
                seen.add(key)
                yield adj


def random_graph(n, p, rng):
    return graph(n, [(i, j) for i in range(n) for j in range(i + 1, n)
                     if rng.random() < p])


def random_tree(n, rng):
    """Uniform labelled tree via a Pruefer sequence."""
    if n == 1:
        return [0]
    prufer = [rng.randrange(n) for _ in range(n - 2)]
    degree = [1] * n
    for x in prufer:
        degree[x] += 1
    d = degree[:]
    leaves = [i for i in range(n) if d[i] == 1]
    heapq.heapify(leaves)
    edges = []
    for x in prufer:
        leaf = heapq.heappop(leaves)
        edges.append((leaf, x))
        d[leaf] -= 1
        d[x] -= 1
        if d[x] == 1:
            heapq.heappush(leaves, x)
    edges.append((heapq.heappop(leaves), heapq.heappop(leaves)))
    return graph(n, edges)


# ------------------------------------------------------- propagation rules

def _force_closure(adj, monitored):
    """Zero-forcing closure of an initially monitored set (bitmask)."""
    n = len(adj)
    full = (1 << n) - 1
    mon = monitored
    while mon != full:
        progressed = False
        m = mon
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            un = adj[v] & ~mon
            if un and un & (un - 1) == 0:
                mon |= un
                progressed = True
        if not progressed:
            break
    return mon


def monitored_closure(adj, S):
    """Vertices monitored by PMU set S (bitmask) under power domination."""
    mon = 0
    m = S
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        mon |= adj[v] | (1 << v)
    return _force_closure(adj, mon)


def is_pds(adj, S):
    return monitored_closure(adj, S) == (1 << len(adj)) - 1


def is_k_fpds_bruteforce(adj, S, k):
    """True iff S stays a PDS after any <= k of its vertices fail."""
    verts = [v for v in range(len(adj)) if (S >> v) & 1]
    for r in range(min(k, len(verts)) + 1):
        for fail in combinations(verts, r):
            T = S
            for v in fail:
                T &= ~(1 << v)
            if not is_pds(adj, T):
                return False
    return True


# ------------------------------------------------------------------- forts

def forts(adj):
    """All zero-forcing forts (nonempty F, no outside vertex with
    exactly one neighbour in F), as bitmasks."""
    n = len(adj)
    full = (1 << n) - 1
    out = []
    for F in range(1, 1 << n):
        ok = True
        rest = full & ~F
        while rest:
            lsb = rest & -rest
            v = lsb.bit_length() - 1
            rest ^= lsb
            if (adj[v] & F).bit_count() == 1:
                ok = False
                break
        if ok:
            out.append(F)
    return out


def closed_neighbourhood(adj, F):
    nf = F
    m = F
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        nf |= adj[v]
    return nf


def fort_neighbourhoods(adj):
    """Distinct closed neighbourhoods N[F] over all forts F."""
    return sorted({closed_neighbourhood(adj, F) for F in forts(adj)})


def minimal_constraints(adj):
    """Inclusion-minimal fort neighbourhoods; the rest are redundant
    for the >= k+1 hitting condition."""
    keep = []
    for nf in sorted(fort_neighbourhoods(adj), key=lambda x: x.bit_count()):
        if not any((m & nf) == m for m in keep):
            keep.append(nf)
    return keep


def satisfies_fort_condition(adj, S, k, constraints=None):
    if constraints is None:
        constraints = fort_neighbourhoods(adj)
    return all((S & nf).bit_count() >= k + 1 for nf in constraints)


def max_feasible_k(adj):
    """Largest k for which a k-FPDS exists: min |N[F]| - 1 over forts,
    since the full vertex set is the most robust candidate."""
    nfs = fort_neighbourhoods(adj)
    return min(nf.bit_count() for nf in nfs) - 1


# -------------------------------------------------------------- optimisation

def gamma_bruteforce(adj, k):
    """(minimum size, number of optima) by subset enumeration, or
    (None, 0) when infeasible.  Uses the fort condition."""
    n = len(adj)
    constraints = fort_neighbourhoods(adj)
    if min(nf.bit_count() for nf in constraints) < k + 1:
        return None, 0
    for size in range(n + 1):
        count = 0
        for verts in combinations(range(n), size):
            S = 0
            for v in verts:
                S |= 1 << v
            if satisfies_fort_condition(adj, S, k, constraints):
                count += 1
        if count:
            return size, count
    return None, 0


def gamma_solver(adj, k):
    """Exact minimum k-FPDS size by branch-and-bound on a violated fort
    constraint.  Returns (size or None, search nodes, #constraints)."""
    n = len(adj)
    constraints = minimal_constraints(adj)
    if min(nf.bit_count() for nf in constraints) < k + 1:
        return None, 0, len(constraints)
    best = [n + 1]
    nodes = [0]

    def rec(S, size):
        nodes[0] += 1
        if size >= best[0]:
            return
        violated = None
        for nf in constraints:
            if (S & nf).bit_count() < k + 1:
                violated = nf
                break
        if violated is None:
            best[0] = size
            return
        cand = [v for v in range(n)
                if (violated >> v) & 1 and not (S >> v) & 1]
        for v in cand:
            rec(S | (1 << v), size + 1)

    rec(0, 0)
    return (best[0] if best[0] <= n else None), nodes[0], len(constraints)


def domination_number(adj):
    n = len(adj)
    closed = [adj[v] | (1 << v) for v in range(n)]
    for size in range(n + 1):
        for verts in combinations(range(n), size):
            S = 0
            for v in verts:
                S |= 1 << v
            if all(S & closed[v] for v in range(n)):
                return size
    return n


def zero_forcing_number(adj):
    n = len(adj)
    full = (1 << n) - 1
    for size in range(n + 1):
        for verts in combinations(range(n), size):
            S = 0
            for v in verts:
                S |= 1 << v
            if _force_closure(adj, S) == full:
                return size
    return n


# ------------------------------------------------------------------- greedy

def greedy_closure(adj):
    """Greedy for k=0: repeatedly add the vertex whose PMU maximises
    the monitored closure (ties: smallest index).  Returns set size."""
    n = len(adj)
    full = (1 << n) - 1
    S = 0
    while True:
        mon = monitored_closure(adj, S)
        if mon == full:
            return S.bit_count()
        best, best_gain = None, -1
        for v in range(n):
            if (S >> v) & 1:
                continue
            gain = monitored_closure(adj, S | (1 << v)).bit_count()
            if gain > best_gain:
                best, best_gain = v, gain
        S |= 1 << best


def greedy_multicover(adj, k, constraints=None):
    """Greedy set multicover on fort constraints: add the vertex
    covering the most still-unsatisfied constraints (ties: smallest
    index).  Returns set size, or None when infeasible."""
    n = len(adj)
    if constraints is None:
        constraints = fort_neighbourhoods(adj)
    need = {nf: k + 1 for nf in constraints}
    S = 0
    while any(v > 0 for v in need.values()):
        best, best_gain = None, -1
        for v in range(n):
            if (S >> v) & 1:
                continue
            gain = sum(1 for nf in constraints
                       if need[nf] > 0 and (nf >> v) & 1)
            if gain > best_gain:
                best, best_gain = v, gain
        if best_gain <= 0:
            return None
        S |= 1 << best
        for nf in constraints:
            if (nf >> best) & 1 and need[nf] > 0:
                need[nf] -= 1
    return S.bit_count()


def greedy_worst_tie(adj, k, constraints=None):
    """Worst-case size of greedy_multicover over all tie-breaking
    choices, by memoised recursion on the chosen set."""
    n = len(adj)
    if constraints is None:
        constraints = fort_neighbourhoods(adj)
    cons = tuple(constraints)
    memo = {}

    def rec(S):
        if S in memo:
            return memo[S]
        need = [max(0, k + 1 - (S & nf).bit_count()) for nf in cons]
        if all(x == 0 for x in need):
            memo[S] = 0
            return 0
        gains = {}
        for v in range(n):
            if (S >> v) & 1:
                continue
            gains[v] = sum(1 for i, nf in enumerate(cons)
                           if need[i] > 0 and (nf >> v) & 1)
        mg = max(gains.values())
        if mg <= 0:
            memo[S] = 10 ** 9
            return memo[S]
        res = 1 + max(rec(S | (1 << v)) for v, g in gains.items()
                      if g == mg)
        memo[S] = res
        return res

    return rec(0)


# ------------------------------------------------------------------- census

def has_induced_p4(adj):
    n = len(adj)
    for verts in combinations(range(n), 4):
        degs = sorted(
            sum(1 for u in verts if u != v and (adj[v] >> u) & 1)
            for v in verts)
        edges = sum(degs) // 2
        if edges == 3 and degs == [1, 1, 2, 2]:
            return True
    return False


def census(n):
    """Exhaustive statistics over all labelled graphs on n vertices."""
    stats = {
        'graphs': 0,
        'gamma0': Counter(),
        'feasible': Counter(),
        'gap1': Counter(),
        'ratio1': Counter(),
        'jumps': Counter(),
        'dom_gap': Counter(),
        'zf_gap': Counter(),
        'greedy0_ratio': Counter(),
        'greedy1_ratio': Counter(),
        'greedy1_worst_tie_ratio': Counter(),
        'near_optimal': Counter(),   # size gamma0+1 sets that are 1-FPDS
        'p4_free': 0,
        'p4_free_gamma': Counter(),
        'max_gap1_example': None,
    }
    for adj in all_graphs(n):
        stats['graphs'] += 1
        constraints = fort_neighbourhoods(adj)
        gammas = []
        for k in range(4):
            size, _ = _gamma_with_constraints(n, constraints, k)
            gammas.append(size)
            if size is not None:
                stats['feasible'][k] += 1
        stats['gamma0'][gammas[0]] += 1
        if gammas[1] is not None:
            gap = gammas[1] - gammas[0]
            stats['gap1'][gap] += 1
            stats['ratio1'][Fraction(gammas[1], gammas[0])] += 1
            ex = stats['max_gap1_example']
            if ex is None or gap > ex[0]:
                stats['max_gap1_example'] = (gap, tuple(adj), tuple(gammas))
            # near-optimal robustness
            size = gammas[0] + 1
            if size <= n:
                total = good = 0
                for verts in combinations(range(n), size):
                    S = 0
                    for v in verts:
                        S |= 1 << v
                    total += 1
                    if satisfies_fort_condition(adj, S, 1, constraints):
                        good += 1
                stats['near_optimal'][(good > 0, Fraction(good, total))] += 1
        for k in range(3):
            if gammas[k] is not None and gammas[k + 1] is not None:
                stats['jumps'][(k, gammas[k + 1] - gammas[k])] += 1
        stats['dom_gap'][domination_number(adj) - gammas[0]] += 1
        stats['zf_gap'][zero_forcing_number(adj) - gammas[0]] += 1
        stats['greedy0_ratio'][
            Fraction(greedy_closure(adj), gammas[0])] += 1
        if gammas[1] is not None:
            stats['greedy1_ratio'][Fraction(
                greedy_multicover(adj, 1, constraints), gammas[1])] += 1
            stats['greedy1_worst_tie_ratio'][Fraction(
                greedy_worst_tie(adj, 1, constraints), gammas[1])] += 1
        if not has_induced_p4(adj):
            stats['p4_free'] += 1
            stats['p4_free_gamma'][tuple(
                g if g is not None else -1 for g in gammas)] += 1
    return stats


def _gamma_with_constraints(n, constraints, k):
    if min(nf.bit_count() for nf in constraints) < k + 1:
        return None, 0
    for size in range(n + 1):
        count = 0
        for verts in combinations(range(n), size):
            S = 0
            for v in verts:
                S |= 1 << v
            if satisfies_fort_condition(None, S, k, constraints):
                count += 1
        if count:
            return size, count
    return None, 0


def verify_fort_characterisation(n):
    """Check fort condition == brute-force failure removal for every
    graph on n vertices, every set S, k = 0, 1, 2.  Returns
    (checks, mismatches).  Uses a precomputed PDS table per graph."""
    checks = mismatches = 0
    for adj in all_graphs(n):
        constraints = fort_neighbourhoods(adj)
        pds = [is_pds(adj, S) for S in range(1 << n)]
        for S in range(1 << n):
            verts = [v for v in range(n) if (S >> v) & 1]
            # worst failure count tolerated: largest k with all
            # <=k removals still PDS (capped at 2 for this check)
            tolerated = -1
            for k in range(3):
                ok = True
                for r in range(min(k, len(verts)) + 1):
                    for fail in combinations(verts, r):
                        T = S
                        for v in fail:
                            T &= ~(1 << v)
                        if not pds[T]:
                            ok = False
                            break
                    if not ok:
                        break
                if ok:
                    tolerated = k
            for k in range(3):
                checks += 1
                if satisfies_fort_condition(adj, S, k, constraints) \
                        != (tolerated >= k):
                    mismatches += 1
    return checks, mismatches
