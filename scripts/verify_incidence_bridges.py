#!/usr/bin/env python3
"""Finite conditional incidence laws and independent exact checks of their coefficients.

Species labels are 0,...,d-1. grid_law returns cumulative species counts
at each requested time, with the terminal time 1 required. fixed_law(k)
returns the counts in a uniform subset of k indexed occurrences. Project
either law with pushforward(law, statistic). sample_grid and sample_fixed
avoid coefficient enumeration and accept an explicit random.Random instance.
"""
from __future__ import annotations

import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import accumulate, combinations, permutations, product
import json
from math import comb, factorial, lcm, prod
from pathlib import Path
from random import Random


def pushforward(law, statistic):
    result = defaultdict(F)
    for state, probability in law.items():
        result[statistic(state)] += probability
    return dict(result)


def splits(n, q):
    """Weak compositions with their multinomial coefficients."""
    if q == 1:
        yield (n,), 1
        return
    for first in range(n + 1):
        for rest, coefficient in splits(n - first, q - 1):
            yield (first, *rest), comb(n, first) * coefficient


class IncidenceKernel:
    def __init__(self, d, table):
        if not isinstance(d, int) or d < 0:
            raise ValueError("invalid number of species")
        self.d = d
        types = Counter()
        for batch, count in table.items():
            batch = tuple(sorted(batch))
            if (not batch or len(batch) != len(set(batch))
                    or any(not isinstance(i, int) or not 0 <= i < d for i in batch)):
                raise ValueError("invalid batch incidence")
            if not isinstance(count, int) or count < 0:
                raise ValueError("multiplicity must be a nonnegative integer")
            if count:
                types[batch] += count
        self.table = dict(sorted(types.items()))
        self.total = sum(types.values())
        self.zero = (0,) * d

    @staticmethod
    def times(grid):
        grid = tuple(grid)
        if any(not isinstance(t, (int, F)) for t in grid):
            raise ValueError("grid times must be exact integers or Fractions")
        times = tuple(map(F, grid))
        if not times or times[-1] != 1 or any(a >= b for a, b in zip((0, *times), times)):
            raise ValueError("grid must be strictly increasing from above 0 through 1")
        return times

    def fixed_law(self, k):
        if not isinstance(k, int) or not 0 <= k <= self.total:
            raise ValueError("invalid retained size")
        ways = {(0, self.zero): 1}
        remaining = self.total
        for batch, count in self.table.items():
            remaining -= count
            updated = defaultdict(int)
            for (degree, state), coefficient in ways.items():
                for n in range(max(0, k - remaining - degree), min(count, k - degree) + 1):
                    new = list(state)
                    for i in batch:
                        new[i] += n
                    updated[degree + n, tuple(new)] += coefficient * comb(count, n)
            ways = updated
        denominator = comb(self.total, k)
        return {state: F(n, denominator) for (_, state), n in ways.items()}

    def scalar_law(self, u):
        if not isinstance(u, (int, F)) or not 0 <= u <= 1:
            raise ValueError("time must be an exact fraction between 0 and 1")
        if u == 0:
            return {self.zero: F(1)}
        return pushforward(self.grid_law([u, 1] if u < 1 else [1]), lambda path: path[0])

    def grid_law(self, grid):
        times = self.times(grid)
        intervals = tuple(b - a for a, b in zip((0, *times), times))
        law = {(self.zero,) * len(times): F(1)}
        for batch, count in self.table.items():
            updated = defaultdict(F)
            for sizes, coefficient in splits(count, len(times)):
                probability = coefficient * prod(p ** n for p, n in zip(intervals, sizes))
                cumulative = tuple(accumulate(sizes))
                for path, mass in law.items():
                    state = [list(row) for row in path]
                    for row, n in zip(state, cumulative):
                        for i in batch:
                            row[i] += n
                    updated[tuple(map(tuple, state))] += probability * mass
            law = updated
        return dict(law)

    def sample_grid(self, grid, rng):
        times = self.times(grid)
        denominator = lcm(*(t.denominator for t in times))
        ends = tuple(int(t * denominator) for t in times)
        rows = [[0] * self.d for _ in times]
        for batch, count in self.table.items():
            for _ in range(count):
                interval = bisect_right(ends, rng.randrange(denominator))
                for i in batch:
                    rows[interval][i] += 1
        for a in range(1, len(rows)):
            rows[a] = [x + y for x, y in zip(rows[a], rows[a - 1])]
        return tuple(map(tuple, rows))

    def sample_fixed(self, k, rng):
        if not isinstance(k, int) or not 0 <= k <= self.total:
            raise ValueError("invalid retained size")
        if not k:
            return self.zero
        retained = rng.sample(list(self.table), k, counts=list(self.table.values()))
        state = [0] * self.d
        for batch in retained:
            for i in batch:
                state[i] += 1
        return tuple(state)


def indexed_counts(events, subset, d):
    return tuple(sum(i in events[e] for e in subset) for i in range(d))


def indexed_grid(d, events, grid):
    intervals = tuple(b - a for a, b in zip((0, *grid), grid))
    law = defaultdict(F)
    for bins in product(range(len(grid)), repeat=len(events)):
        path = tuple(indexed_counts(events, [e for e, b in enumerate(bins) if b <= a], d)
                     for a in range(len(grid)))
        law[path] += prod(intervals[b] for b in bins)
    return dict(law)


def moments(compressed_law):
    ea = sum(a * p for (a, _), p in compressed_law.items())
    eb = sum(b * p for (_, b), p in compressed_law.items())
    return ea, eb, sum(a * b * p for (a, b), p in compressed_law.items()) - ea * eb


def check_case(name, d, table, grid):
    kernel = IncidenceKernel(d, table)
    events = [batch for batch, n in table.items() for _ in range(n)]
    m = len(events)
    end = indexed_counts(events, range(m), d)
    assert kernel.scalar_law(0) == {(0,) * d: F(1)}
    law = kernel.grid_law(grid)
    assert law == indexed_grid(d, events, grid) and sum(law.values()) == 1
    rng = Random(105)
    assert kernel.sample_grid(grid, rng) in law
    # A weighted threshold score exercises projections, including missed thresholds
    # and large weight disparities. Unconditioned clock rates are absent by design.
    weights = tuple(F(1, 7**i) for i in range(d))
    thresholds = tuple(max(1, (n + 1)//2 + i % 2) for i, n in enumerate(end))
    def score(state):
        return sum(w for n, r, w in zip(state, thresholds, weights) if n >= r)

    fixed = []
    for k in range(m + 1):
        direct = Counter(indexed_counts(events, subset, d) for subset in combinations(range(m), k))
        direct = {state: F(n, comb(m, k)) for state, n in direct.items()}
        fixed.append(kernel.fixed_law(k))
        assert fixed[-1] == direct and kernel.sample_fixed(k, rng) in direct
    moment_checks = 0
    for a, u in enumerate(grid):
        marginal = pushforward(law, lambda path: path[a])
        assert marginal == kernel.scalar_law(u)
        mixed = defaultdict(F)
        for k in range(m + 1):
            pk = comb(m, k) * u**k * (1 - u)**(m-k)
            if pk:
                for state, p in fixed[k].items():
                    mixed[state] += p * pk
        assert marginal == mixed
        for b, v in enumerate(grid):
            for i, j in product(range(d), repeat=2):
                pair = pushforward(law, lambda path: (path[a][i], path[b][j]))
                overlap = sum(i in batch and j in batch for batch in events)
                assert moments(pair) == (u * end[i], v * end[j], (min(u, v) - u*v) * overlap)
                moment_checks += 1

    # Two prefixes of one uniform permutation. Enumerating nested subsets
    # is independent of the iid-uniform and multinomial constructions.
    rank_checks = 0
    for k, ell in {(0, m), (m // 3, (2*m + 2)//3), (m//2, m//2)}:
        pairs = Counter()
        for outer in combinations(range(m), ell):
            for inner in combinations(outer, k):
                pairs[indexed_counts(events, inner, d), indexed_counts(events, outer, d)] += 1
        joint = {s: F(n, comb(m, ell) * comb(ell, k)) for s, n in pairs.items()}
        assert pushforward(joint, lambda s: s[0]) == fixed[k]
        assert pushforward(joint, lambda s: s[1]) == fixed[ell]
        if m > 1:
            for i, j in product(range(d), repeat=2):
                projected = pushforward(joint, lambda s: (s[0][i], s[1][j]))
                overlap = sum(i in batch and j in batch for batch in events)
                covariance = F(k*(m-ell), m*(m-1)) * (overlap - F(end[i]*end[j], m))
                assert moments(projected) == (F(k*end[i], m), F(ell*end[j], m), covariance)
                rank_checks += 1

    score_law = pushforward(law, lambda path: score(path[0]))
    return {"record": name, "multiplicity": m, "time_grid": list(map(str, grid)),
            "grid_support": len(law), "fixed_sizes": len(fixed),
            "two_time_moments_checked": moment_checks, "two_prefix_moments_checked": rank_checks,
            "thresholds": thresholds, "first_time_score_mean": str(sum(s*p for s, p in score_law.items()))}


def rank_time_threshold_check():
    # Independent rank permutation and pooled multinomial interval sizes.
    # Use distinct occurrences even for the two identical pair types.
    events = [(0, 1), (0, 1), (1, 2), (2,), (0, 2)]
    thresholds = (2, 3, 1)
    m = len(events)
    grid = (F(1, 5), F(3, 4), F(1))
    intervals = tuple(b - a for a, b in zip((0, *grid), grid))
    ranks = Counter()
    for order in permutations(range(m)):
        hits = [[k for k, e in enumerate(order, 1) if i in events[e]] for i in range(3)]
        ranks[tuple(times[r-1] for times, r in zip(hits, thresholds))] += 1

    # Integrate the independent total-count path, retaining threshold co-hits.
    bins = defaultdict(F)
    for sizes, coefficient in splits(m, len(grid)):
        ends = tuple(accumulate(sizes))
        mass = coefficient * prod(p**n for p, n in zip(intervals, sizes)) / factorial(m)
        for positions, n in ranks.items():
            crossing = tuple(next(a for a, k in enumerate(ends) if k >= rank) for rank in positions)
            bins[crossing] += n * mass
    law = IncidenceKernel(3, Counter(events)).grid_law(grid)
    def first_bins(path):
        return tuple(next(a for a, row in enumerate(path) if row[i] >= r)
                     for i, r in enumerate(thresholds))
    assert bins == pushforward(law, first_bins)
    return {"indexed_orders": factorial(m), "threshold_rank_vectors": len(ranks),
            "threshold_grid_vectors": len(bins)}


def marked_edge_fibers():
    """Exact threshold-one tilt on a complete component, with or without pins.

    Pair means are integer multiples of log(2). The unconditional edge-support
    probabilities, the endpoint mark probabilities given a total, and all
    coefficients of the active-score PGFs are therefore rational.
    """
    def support_law(multipliers):
        probabilities = [1 - F(1, 2**m) for m in multipliers]
        return {tuple(j for j, present in enumerate(bits) if present):
                prod(p if bit else 1 - p for bit, p in zip(bits, probabilities))
                for bits in product((False, True), repeat=len(multipliers))}

    def squared_modulus(pgf):
        # exp(z) = (b^2-1 + 2bi)/(b^2+1) lies exactly on the unit circle.
        re = sum(mass * powers[k][0] for k, mass in pgf.items())
        im = sum(mass * powers[k][1] for k, mass in pgf.items())
        return re**2 + im**2

    b = 127
    re, im = F(b*b-1, b*b+1), F(2*b, b*b+1)
    weights = (1, 3, 2, 1)
    powers = [(F(1), F(0))]
    for _ in range(sum(weights)):
        x, y = powers[-1]
        powers.append((re*x-im*y, im*x+re*y))
    edges = list(combinations(range(4), 2))
    internal = support_law((1, 2, 3, 1, 2, 1))
    target_means = (1, 3, 2, 1)
    results = []
    for present, absent in [((), ()), ((2,), (3,))]:
        free = tuple(j for j in range(4) if j not in present + absent)
        counts = [target_means[j] for j in free]
        # Compute each active-score polynomial after all star-edge supports
        # have been revealed, integrating over the six internal clique edges.
        conditional = {}
        support = support_law(counts)
        for marks in support:
            discovered = set(present) | {free[j] for j in marks}
            law = defaultdict(F)
            for occupied, probability in internal.items():
                hit = discovered | {v for j in occupied for v in edges[j]}
                law[sum(weights[v] for v in hit)] += probability
            conditional[marks] = law
        partition = defaultdict(F)
        for marks, probability in support.items():
            for score, mass in conditional[marks].items():
                partition[score] += probability * mass
        denominator = squared_modulus(partition)
        density_norm_sq = sum(p * squared_modulus(conditional[a]) for a, p in support.items()) / denominator
        assert 1 <= density_norm_sq <= 4

        # Adjoin one incidence mark to a common list in each step. Independently,
        # inclusion-exclusion gives P(exact set A|n marks) from subset powers.
        marks_law = {(): F(1)}
        for n in range(9):
            expected = defaultdict(F)
            for subset in support:
                probability = sum((-1)**(len(subset)-length)
                                  * F(sum(counts[j] for j in chosen), sum(counts))**n
                                  for length in range(len(subset)+1)
                                  for chosen in combinations(subset, length))
                assert probability == marks_law.get(subset, 0)
                for score, mass in conditional[subset].items():
                    expected[score] += probability * mass
            assert sum(expected.values()) == 1 and squared_modulus(expected) <= 4 * denominator
            updated = defaultdict(F)
            for subset, probability in marks_law.items():
                for j, count in enumerate(counts):
                    extended = tuple(sorted(set(subset) | {j}))
                    updated[extended] += probability * F(count, sum(counts))
            marks_law = updated
        results.append({"fixed_present_edges": len(present), "fixed_absent_edges": len(absent),
                        "active_vertices": 4, "free_incident_edges": len(free),
                        "checked_mark_totals": 9, "density_L2_squared_at_most_four": True})
    return results


def line_graph_neighborhood_loads():
    # The neighbors of an edge in the line graph of a complete bipartite
    # graph form two disjoint cliques. Any induced neighborhood is indexed
    # by its two surviving clique sizes. This exercises the good/bad split.
    q, kappa = 2, 5
    checks = split_checks = 0
    for left, right in product(range(10), range(7)):
        degrees = [left - 1] * left + [right - 1] * right
        d = len(degrees)
        assert sum(F(1, 1 + m) for m in degrees) <= q
        for rate in (F(1, 100), F(1), F(100)):
            rates = [rate * (1 + i % kappa) for i in range(d)]
            load = sum(min(1, a / (1 + rate*m)) for a, m in zip(rates, degrees))
            assert load <= 2*kappa*q
            checks += 1
            if d > 4*q:
                good = [i for i, m in enumerate(degrees) if 2*q*(1+m) >= d]
                assert 2*len(good) >= d and min(degrees[i] for i in good) >= F(d, 4*q)
                mu = sum(rates[i] for i in good)
                assert mu >= rate*d/2 and mu/(1 + rate*F(d, 4*q)) <= 4*kappa*q
                split_checks += 1
    return {"active_neighborhoods_and_rate_scales": checks,
            "large_neighborhood_splits": split_checks, "neighborhood_independence_bound": q}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run without -O or -OO to enable verification.")
    grid = (F(1, 4), F(2, 3), F(1))
    designs = [
        ("empty record", 2, {}, grid),
        ("marginal record A", 3, {(0, 1): 1, (2,): 1}, grid),
        ("marginal record B", 3, {(0, 2): 1, (1,): 1}, grid),
        ("overlapping hyperedges", 4, {(0, 1, 2): 2, (0, 2, 3): 1, (1,): 2}, grid),
        ("repeated triangle", 3, {(0, 1): 2, (1, 2): 1, (0, 2): 2}, grid),
        ("path", 5, {(i, i+1): 1 for i in range(4)}, grid),
        ("cycle", 5, {(i, (i+1) % 5): 1 for i in range(5)}, grid),
        ("branching tree", 6, {(0, 1): 1, (0, 2): 1, (0, 3): 1, (1, 4): 1, (1, 5): 1}, grid),
        ("complete graph", 4, {pair: 1 for pair in combinations(range(4), 2)}, grid),
        ("complete bipartite", 5, {(i, j): 1 for i in (0, 1) for j in (2, 3, 4)}, grid),
        ("near-empty high-threshold hub", 5, {(0, 1): 7, (0, 2): 1, (0, 3): 1, (0, 4): 1}, (F(1, 1000), F(1))),
        ("near-full high-threshold hub", 5, {(0, 1): 7, (0, 2): 1, (0, 3): 1, (0, 4): 1}, (F(999, 1000), F(1))),
    ]
    rows = [check_case(*case) for case in designs]
    _, d, first, _ = designs[1]
    _, _, second, _ = designs[2]
    left, right = IncidenceKernel(d, first), IncidenceKernel(d, second)
    assert left.fixed_law(2) == right.fixed_law(2) and left.fixed_law(1) != right.fixed_law(1)
    # One observed pair at time 1/2 can only be retained or deleted whole.
    pair = IncidenceKernel(2, {(0, 1): 1})
    assert pushforward(pair.grid_law([F(1, 2), 1]), lambda x: x[0]) == {(0, 0): F(1, 2), (1, 1): F(1, 2)}
    report = {"status": "passed", "arithmetic": "exact integer and rational enumeration",
              "scope": "terminal-record bridges and explicit clique mark fibers; sampler support checks only",
              "marginal_count_counterexample": True, "one_shared_event": True,
              "pooled_time_change_at_thresholds": rank_time_threshold_check(),
              "clique_mark_fibers_at_rational_complex_tilt": marked_edge_fibers(),
              "line_graph_neighborhood_loads": line_graph_neighborhood_loads(),
              "cases": rows, "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest()}
    out = json.dumps(report, indent=2) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(out, encoding="utf-8")
        print(f"Wrote {args.output}")
    else:
        print(out, end="")


if __name__ == "__main__":
    main()
