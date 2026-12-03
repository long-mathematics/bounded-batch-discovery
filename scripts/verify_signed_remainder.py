#!/usr/bin/env python3
"""Exact finite checks for the cancellation-preserving zero-bias remainder.

Only Python's standard library is used. Every probability and identity is
computed with fractions.Fraction; checks remain active under ``python -O``.

``signed_remainder_audit`` is a reusable O(s log s) preprocessing routine for
a rational probability law with s support points. Its returned object evaluates
the ordinary CDF, zero-bias CDF and signed remainder in O(log s) time.

The binomial transport checks concern scalar monotone couplings with prescribed
conditional marginals. They do NOT certify an incidence-preserving coupling,
nor a counterexample to the specific shared-mark switch in the pair manuscript.
Finite checks supplement, and do not prove, the asymptotic arguments.
"""

from __future__ import annotations

import argparse
from bisect import bisect_left, bisect_right
from dataclasses import dataclass
from fractions import Fraction
import hashlib
from itertools import product
import json
from math import comb
from pathlib import Path
import sys
from typing import Iterable, Mapping


Rational = int | Fraction


def rational(value: Rational) -> Fraction:
    """Accept exact rational inputs, rejecting silently rounded floats."""
    if not isinstance(value, (int, Fraction)):
        raise TypeError("Expected an int or Fraction, not an inexact value")
    return Fraction(value)


class Checks:
    def __init__(self) -> None:
        self.count = 0

    def require(self, condition: bool, label: str) -> None:
        self.count += 1
        if not condition:
            raise ArithmeticError(label)

    def equal(self, actual: object, expected: object, label: str) -> None:
        self.count += 1
        if actual != expected:
            raise ArithmeticError(f"{label}: actual={actual!r}; expected={expected!r}")


@dataclass(frozen=True)
class FiniteRemainderAudit:
    support: tuple[Fraction, ...]
    probabilities: tuple[Fraction, ...]
    prefix_mass: tuple[Fraction, ...]
    prefix_first: tuple[Fraction, ...]
    prefix_second: tuple[Fraction, ...]
    mean: Fraction
    variance: Fraction
    supremum_absolute_remainder: Fraction
    maximizing_cutoff: Fraction
    maximizing_side: str

    def _index(self, cutoff: Rational, side: str) -> int:
        t = rational(cutoff)
        if side == "right":
            return bisect_right(self.support, t)
        if side == "left":
            return bisect_left(self.support, t)
        raise ValueError("side must be 'right' (<=) or 'left' (<)")

    def evaluate(self, cutoff: Rational, side: str = "right") -> dict[str, Fraction]:
        """Return F(t), F_*(t), R(t) (or ordinary-CDF left limits).

        The translated zero-bias law Y* is defined by
        Cov(Y, f(Y)) = Var(Y) E[f'(Y*)]. Its CDF is continuous, so only
        the ordinary CDF, and hence R, depends on the side convention.
        """
        t = rational(cutoff)
        k = self._index(t, side)
        mass = self.prefix_mass[k]
        first = self.prefix_first[k]
        second = self.prefix_second[k]
        zero_bias_numerator = self.mean * t * mass - (self.mean + t) * first + second
        return {
            "cdf": mass,
            "zero_bias_cdf": zero_bias_numerator / self.variance,
            "remainder": zero_bias_numerator - self.variance * mass,
        }

    def zero_bias_centered_moment(self, order: int) -> Fraction:
        """Integrate (Y* - E Y)^order against its piecewise constant density."""
        if order < 0:
            raise ValueError("moment order must be nonnegative")
        answer = Fraction(0)
        for k in range(1, len(self.support)):
            a = self.support[k - 1] - self.mean
            b = self.support[k] - self.mean
            density = (self.mean * self.prefix_mass[k] - self.prefix_first[k]) / self.variance
            answer += density * (b ** (order + 1) - a ** (order + 1)) / (order + 1)
        return answer

    def summary(self) -> dict[str, object]:
        return {
            "support_size": len(self.support),
            "mean": str(self.mean),
            "variance": str(self.variance),
            "sup_abs_R": str(self.supremum_absolute_remainder),
            "maximizer": {"cutoff": str(self.maximizing_cutoff), "side": self.maximizing_side},
        }


def signed_remainder_audit(
    law: Mapping[Rational, Rational] | Iterable[tuple[Rational, Rational]],
) -> FiniteRemainderAudit:
    """Build an exact signed-remainder evaluator in O(s log s) arithmetic steps.

    Equal support values are combined. Zero masses are omitted. Positive
    variance and exact total mass one are required. The extremum is evaluated
    at both sides of every atom: R is affine and nondecreasing between atoms,
    with downward jump -Var(Y) P(Y=t), and vanishes beyond the support.
    Complexity counts rational operations; it does not bound integer bit cost.
    """
    items = law.items() if isinstance(law, Mapping) else law
    masses: dict[Fraction, Fraction] = {}
    for value, probability in items:
        x, p = rational(value), rational(probability)
        if p < 0:
            raise ValueError("Probabilities must be nonnegative")
        if p:
            masses[x] = masses.get(x, Fraction(0)) + p
    if sum(masses.values(), Fraction(0)) != 1:
        raise ValueError("The probability masses must sum exactly to one")
    support = tuple(sorted(masses))
    probabilities = tuple(masses[x] for x in support)
    mean = sum((x * p for x, p in zip(support, probabilities)), Fraction(0))
    second_moment = sum((x * x * p for x, p in zip(support, probabilities)), Fraction(0))
    variance = second_moment - mean * mean
    if variance <= 0:
        raise ValueError("A positive-variance law is required")
    pm, p1, p2 = [Fraction(0)], [Fraction(0)], [Fraction(0)]
    maximum = Fraction(0)
    maximizing_cutoff, maximizing_side = support[0], "left"
    for x, p in zip(support, probabilities):
        numerator_left = mean * x * pm[-1] - (mean + x) * p1[-1] + p2[-1]
        left = numerator_left - variance * pm[-1]
        right = left - variance * p
        for side, value in (("left", left), ("right", right)):
            if abs(value) > maximum:
                maximum = abs(value)
                maximizing_cutoff, maximizing_side = x, side
        pm.append(pm[-1] + p)
        p1.append(p1[-1] + x * p)
        p2.append(p2[-1] + x * x * p)
    return FiniteRemainderAudit(
        support, probabilities, tuple(pm), tuple(p1), tuple(p2), mean, variance,
        maximum, maximizing_cutoff, maximizing_side,
    )


def comparison_cutoffs(audit: FiniteRemainderAudit) -> list[Fraction]:
    values = set(audit.support)
    values.add(audit.support[0] - 1)
    values.add(audit.support[-1] + 1)
    values.update((a + b) / 2 for a, b in zip(audit.support, audit.support[1:]))
    return sorted(values)


def verify_finite_law(audit: FiniteRemainderAudit, checks: Checks, name: str) -> dict[str, object]:
    """Independent O(s^2) validation of the O(s log s) preprocessing routine."""
    before = checks.count
    cutoffs = comparison_cutoffs(audit)
    for t in cutoffs:
        numerator = sum(
            ((audit.mean - x) * max(t - x, Fraction(0)) * p
             for x, p in zip(audit.support, audit.probabilities)), Fraction(0),
        )
        for side in ("left", "right"):
            cdf = sum(
                (p for x, p in zip(audit.support, audit.probabilities)
                 if (x < t if side == "left" else x <= t)), Fraction(0),
            )
            result = audit.evaluate(t, side)
            checks.equal(result["cdf"], cdf, f"{name}: {side} CDF at {t}")
            checks.equal(result["zero_bias_cdf"], numerator / audit.variance,
                         f"{name}: zero-bias CDF at {t} ({side})")
            checks.equal(result["remainder"], numerator - audit.variance * cdf,
                         f"{name}: prefix/direct R at {t} ({side})")
            checks.require(0 <= result["zero_bias_cdf"] <= 1,
                           f"{name}: zero-bias probability range at {t}")
    for x, p in zip(audit.support, audit.probabilities):
        left, right = audit.evaluate(x, "left"), audit.evaluate(x, "right")
        checks.equal(right["remainder"] - left["remainder"], -audit.variance * p,
                     f"{name}: atom jump at {x}")
        checks.equal(right["zero_bias_cdf"], left["zero_bias_cdf"],
                     f"{name}: zero-bias continuity at {x}")
    for k in range(1, len(audit.support)):
        checks.require(audit.mean * audit.prefix_mass[k] - audit.prefix_first[k] >= 0,
                       f"{name}: nonnegative interval slope {k}")
    direct_supremum = max(
        abs(audit.evaluate(t, side)["remainder"])
        for t in cutoffs for side in ("left", "right")
    )
    checks.equal(audit.supremum_absolute_remainder, direct_supremum,
                 f"{name}: exact atom supremum")
    for order in range(7):
        centered_moment = sum(
            (p * (x - audit.mean) ** (order + 2)
             for x, p in zip(audit.support, audit.probabilities)), Fraction(0),
        )
        checks.equal(
            audit.zero_bias_centered_moment(order),
            centered_moment / ((order + 1) * audit.variance),
            f"{name}: zero-bias moment recurrence at order {order}",
        )
    return {"name": name, **audit.summary(), "cutoffs_checked": len(cutoffs),
            "checks": checks.count - before, "zero_bias_moment_orders": list(range(7))}


def binomial_law(n: int) -> dict[Fraction, Fraction]:
    return {Fraction(k): Fraction(comb(n, k), 2 ** n) for k in range(n + 1)}


def endpoint_remainders(
    coupling: Mapping[tuple[int, int], Fraction], audit: FiniteRemainderAudit,
    coefficient: Fraction, cutoff: Fraction, side: str,
) -> tuple[Fraction, Fraction, Fraction]:
    """Compute B,C,J with p=q=1/2 directly from a scalar endpoint coupling."""
    t = cutoff
    endpoint_mass = crossing_signed = crossing_length = Fraction(0)
    for (lower, upper), probability in coupling.items():
        displacement = upper - lower
        lower_in = lower < t if side == "left" else lower <= t
        upper_in = upper < t if side == "left" else upper <= t
        endpoint_mass += probability * displacement * (int(lower_in) + int(upper_in)) / 2
        crosses = lower < t <= upper if side == "left" else lower <= t < upper
        if crosses:
            crossing_signed += probability * (t - lower - Fraction(displacement, 2))
            crossing_length += probability * displacement
    bias = coefficient * (endpoint_mass - audit.evaluate(t, side)["cdf"])
    return bias, coefficient * crossing_signed, coefficient * crossing_length


def verify_binomial_transport(m: int, checks: Checks) -> dict[str, object]:
    before = checks.count
    n = m ** 4
    a = (n - m) // 2
    b = a + m
    epsilon = Fraction(1, 4 * m * m)
    base = binomial_law(n - 1)
    coupling = {(int(k), int(k) + 1): p for k, p in base.items()}
    for k in range(a, b):
        coupling[(k, k + 1)] -= epsilon
    coupling[(a, b)] = coupling.get((a, b), Fraction(0)) + epsilon
    for k in range(a + 1, b):
        coupling[(k, k)] = coupling.get((k, k), Fraction(0)) + epsilon
    coupling = {pair: p for pair, p in coupling.items() if p}
    for (lower, upper), p in coupling.items():
        checks.require(p >= 0, f"m={m}: nonnegative transport probability")
        checks.require(upper >= lower, f"m={m}: monotone scalar transport")
    checks.equal(sum(coupling.values(), Fraction(0)), Fraction(1), f"m={m}: total mass")
    lower_law: dict[Fraction, Fraction] = {}
    upper_law: dict[Fraction, Fraction] = {}
    for (lower, upper), p in coupling.items():
        lower_law[Fraction(lower)] = lower_law.get(Fraction(lower), Fraction(0)) + p
        upper_law[Fraction(upper)] = upper_law.get(Fraction(upper), Fraction(0)) + p
    checks.equal(lower_law, base, f"m={m}: preserved lower marginal")
    checks.equal(upper_law, {k + 1: p for k, p in base.items()},
                 f"m={m}: preserved upper marginal")
    first = sum((p * (upper - lower) for (lower, upper), p in coupling.items()), Fraction(0))
    second = sum((p * (upper - lower) ** 2 for (lower, upper), p in coupling.items()), Fraction(0))
    checks.equal(first, Fraction(1), f"m={m}: E D")
    checks.equal(second, 1 + epsilon * m * (m - 1), f"m={m}: E D^2")
    audit = signed_remainder_audit(binomial_law(n))
    checks.equal(audit.mean, Fraction(n, 2), f"m={m}: binomial mean")
    checks.equal(audit.variance, Fraction(n, 4), f"m={m}: binomial variance")
    coefficient = Fraction(n, 4)
    checks.require(coefficient * second <= 3 * audit.variance,
                   f"m={m}: quadratic cost satisfies 3WV with W=1")
    law_report = verify_finite_law(audit, checks, f"Bin({n},1/2)")
    cutoffs = comparison_cutoffs(audit)
    for t in cutoffs:
        for side in ("left", "right"):
            bias, crossing, length = endpoint_remainders(coupling, audit, coefficient, t, side)
            checks.equal(bias + crossing, audit.evaluate(t, side)["remainder"],
                         f"m={m}: signed recombination at {t} ({side})")
            checks.require(abs(crossing) <= length,
                           f"m={m}: signed crossing bounded by J at {t} ({side})")
    bias_a, crossing_a, length_a = endpoint_remainders(coupling, audit, coefficient, Fraction(a), "right")
    checks.equal(bias_a, Fraction(n, 8) * epsilon * (m - 1), f"m={m}: modified B(a)")
    checks.equal(length_a, Fraction(n, 4) * (base[Fraction(a)] + epsilon * (m - 1)),
                 f"m={m}: modified J(a)")
    checks.equal(bias_a + crossing_a, -Fraction(n, 8) * base[Fraction(a)],
                 f"m={m}: invariant R(a)")
    checks.equal(audit.supremum_absolute_remainder, Fraction(n, 8) * max(base.values()),
                 f"m={m}: exact binomial remainder supremum")
    return {
        "m": m, "n": n, "a": a, "b": b, "epsilon": str(epsilon),
        "scalar_coupling_support_size": len(coupling),
        "E_D": str(first), "E_D_squared": str(second),
        "aggregate_quadratic_cost": str(coefficient * second),
        "B_at_a": str(bias_a), "C_at_a": str(crossing_a), "J_at_a": str(length_a),
        "R_at_a": str(bias_a + crossing_a),
        "sup_abs_R": str(audit.supremum_absolute_remainder),
        "W_sqrt_V": str(Fraction(m * m, 2)),
        "B_at_a_over_W_sqrt_V": str(bias_a / Fraction(m * m, 2)),
        "checks": checks.count - before, "law_audit": law_report,
        "scope": "Scalar conditional marginals only; not an incidence-preserving switch.",
    }


def independent_weighted_bernoulli_law() -> dict[Fraction, Fraction]:
    weights = (Fraction(1, 3), Fraction(2, 5), Fraction(7, 6))
    probabilities = (Fraction(1, 4), Fraction(2, 3), Fraction(3, 5))
    law: dict[Fraction, Fraction] = {}
    for bits in product((0, 1), repeat=len(weights)):
        value = sum((weight * bit for weight, bit in zip(weights, bits)), Fraction(0))
        probability = Fraction(1)
        for bit, p in zip(bits, probabilities):
            probability *= p if bit else 1 - p
        law[value] = law.get(value, Fraction(0)) + probability
    return law


def pair_incidence_law() -> dict[Fraction, Fraction]:
    """Threshold-one triangle with a pendant edge; four independent p=1/2 bits.

    It is the exact coverage law of four independent Poisson pair clocks of
    mean log(2): only whether each clock is zero matters at threshold one.
    No floating-point evaluation of log(2) is needed.
    """
    edges = ((0, 1), (1, 2), (2, 0), (2, 3))
    weights = (Fraction(1), Fraction(2, 3), Fraction(3, 2), Fraction(1, 4))
    law: dict[Fraction, Fraction] = {}
    for bits in product((0, 1), repeat=len(edges)):
        present: set[int] = set()
        for bit, edge in zip(bits, edges):
            if bit:
                present.update(edge)
        value = sum((weights[i] for i in present), Fraction(0))
        law[value] = law.get(value, Fraction(0)) + Fraction(1, 2 ** len(edges))
    return law


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Write the exact verification report to this JSON path")
    args = parser.parse_args()
    checks = Checks()
    transports = [verify_binomial_transport(m, checks) for m in (2, 3, 4)]
    laws = [
        verify_finite_law(signed_remainder_audit(independent_weighted_bernoulli_law()),
                          checks, "rational weighted independent Bernoulli sum"),
        verify_finite_law(signed_remainder_audit(pair_incidence_law()),
                          checks, "dependent threshold-one triangle with pendant pair"),
    ]
    report = {
        "status": "passed", "arithmetic": "fractions.Fraction; exact rational identities",
        "python_version": sys.version, "python_optimization_level": sys.flags.optimize,
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "checks": checks.count, "binomial_transports": transports, "finite_laws": laws,
        "implementation": {
            "preprocessing": "O(s log s) rational operations for s support points",
            "evaluation": "O(log s) rational operations per cutoff",
            "validation": "Independent direct sums; O(s^2) checks per law",
            "assertions": "Explicit exceptions; checks remain active under python -O",
        },
        "limitations": [
            "Finite exact identities do not prove the asymptotic binomial estimates.",
            "The transport examples preserve scalar conditional marginals and monotonicity only.",
            "They do not give incidence-preserving couplings or refute the repository's specified shared-mark switch.",
            "No threshold-uniform optimal-rate theorem for arbitrary pair graphs is certified here.",
        ],
    }
    rendered = json.dumps(report, indent=2) + "\n"
    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(rendered, encoding="utf-8")
    print(rendered, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
