#!/usr/bin/env python3
"""Exact finite checks for positivity and optimal masking-prefix normalization.

These checks support the accompanying proofs and are not substitutes for them.
No external dependencies are required.
The JSON report is written beside this file.
"""

from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import json
import random
import time


@lru_cache(None)
def gaussian(n, k, q):
    if k < 0 or k > n:
        return 0
    if k == 0 or k == n:
        return 1
    return gaussian(n - 1, k - 1, q) + q ** k * gaussian(n - 1, k, q)


def product(values):
    out = F(1)
    for value in values:
        out *= value
    return out


def poly_add(a, b):
    out = [F(0)] * max(len(a), len(b))
    for i, x in enumerate(a):
        out[i] += x
    for i, x in enumerate(b):
        out[i] += x
    return out


def poly_mul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def poly_eval(a, x):
    out = F(0)
    for c in reversed(a):
        out = out * x + c
    return out


def symmetric(nodes, degree):
    coefficients = [F(1)]
    for x in nodes:
        coefficients = poly_mul(coefficients, [F(1), x])
    return coefficients[degree] if degree < len(coefficients) else F(0)


def chi(u, q):
    return product(1 - F(1, q ** b) for b in range(2, u + 2))


def interpolant(k, h, q):
    nodes = [F(1, q ** (k + i)) for i in range(1, h + 1)]
    coefficients = [F(0)]
    basis = [F(1)]
    newton = []
    for s in range(h):
        c = F(gaussian(k + s - 1, k - 1, q), 1) / chi(k + s, q)
        newton.append(c)
        coefficients = poly_add(coefficients, [c * x for x in basis])
        basis = poly_mul(basis, [-nodes[s], F(1)])
    return coefficients, newton, nodes, basis


def step(row, k, q):
    out = [F(0)] * len(row)
    for i, mass in enumerate(row):
        x = F(1, q ** (k + i + 1))
        out[i] += mass * x
        if i:
            out[i - 1] += mass * (1 - x)
    return out


def matrix_polynomial(coefficients, k, h, q):
    matrix = []
    for i in range(h):
        row = [F(int(i == j)) for j in range(h)]
        result = [F(0)] * h
        for c in coefficients:
            result = [a + c * b for a, b in zip(result, row)]
            row = step(row, k, q)
        matrix.append(result)
    return matrix


def multiply(a, b):
    h = len(a)
    return [[sum(a[i][s] * b[s][j] for s in range(h))
             for j in range(h)] for i in range(h)]


def encoded(value):
    return str(value.numerator) if value.denominator == 1 else str(value)


def check_case(q, k, h, rng):
    weights, newton, nodes, annihilator = interpolant(k, h, q)
    filt = [F(1)]
    for a in range(k):
        filt = poly_mul(filt, [F(1), F(-q ** a)])
    assert all(poly_eval(weights, x) * poly_eval(filt, x) == 1 for x in nodes)
    ratios_checked = 0
    for j, weight in enumerate(weights):
        terms = [newton[j + t] * symmetric(nodes[:j + t], t)
                 for t in range(h - j)]
        assert weight == sum((-1) ** t * term for t, term in enumerate(terms))
        for t in range(len(terms) - 1):
            expected = (
                F(1, q ** (t + 2)) * (1 - F(1, q ** (k + j + t)))
                / ((1 - F(1, q ** (t + 1)))
                   * (1 - F(1, q ** (k + j + t + 2))))
            )
            assert terms[t + 1] / terms[t] == expected
            assert 0 < expected < F(1, q * (q - 1))
            ratios_checked += 1
        assert newton[j] / 2 <= weight <= newton[j]
        assert weight > 0

    inverse = matrix_polynomial(weights, k, h, q)
    for i in range(1, h + 1):
        for j in range(1, h + 1):
            expected = F(0)
            if i >= j:
                expected = F(gaussian(k + i - j - 1, k - 1, q)) / product(
                    1 - F(1, q ** b) for b in range(j + 1, k + j + 1)
                )
            assert inverse[i - 1][j - 1] == expected

    p_matrix = matrix_polynomial(filt, k, h, q)
    assert multiply(inverse, p_matrix) == [
        [F(int(i == j)) for j in range(h)] for i in range(h)
    ]
    norms = [sum(map(abs, row)) for row in inverse]
    assert all(a < b for a, b in zip(norms, norms[1:]))
    Z = sum(map(abs, weights))
    assert Z == sum(weights) == norms[-1]
    geometric_sum = sum(F(q ** ((k - 1) * a)) for a in range(h))
    assert geometric_sum <= Z
    # A finite, rigorous upper constant suffices for this check.
    # kappa_q < 4 implies (1-q^{-1})*kappa_q^2 < 16*(1-q^{-1}).
    assert Z < 16 * (1 - F(1, q)) * geometric_sum

    row = [F(int(j == h - 1)) for j in range(h)]
    for power in range(h + 3):
        assert sum(row) == 1 if power < h else 0 < sum(row) < 1
        row = step(row, k, q)

    perturbations = 0
    for _ in range(6):
        extra = [F(rng.randrange(-3, 4)) for _ in range(3)]
        candidate = poly_add(weights, poly_mul(annihilator, extra))
        assert matrix_polynomial(candidate, k, h, q) == inverse
        assert sum(map(abs, candidate)) >= Z
        if any(extra):
            assert sum(map(abs, candidate)) > Z
        perturbations += 1

    return {
        "q": q, "k": k, "ell": k + h, "h": h,
        "all_weights_positive": True,
        "normalization": encoded(Z),
        "geometric_lower_bound": encoded(geometric_sum),
        "normalization_ratio": float(Z / geometric_sum),
        "adjacent_term_ratios_checked": ratios_checked,
        "higher_degree_exact_inverse_checks": perturbations,
    }


def main():
    started = time.perf_counter()
    rng = random.Random(20261217)
    cases = [check_case(q, k, h, rng)
             for q in (2, 3, 4, 5, 7, 8)
             for k in range(1, 7)
             for h in range(1, 9)]
    result = {
        "status": "all assertions passed",
        "scope": "Finite exact-rational checks of algebraic proof components only.",
        "case_count": len(cases),
        "adjacent_term_ratio_count": sum(c["adjacent_term_ratios_checked"] for c in cases),
        "higher_degree_inverse_count": sum(c["higher_degree_exact_inverse_checks"] for c in cases),
        "largest_normalization_ratio": max(c["normalization_ratio"] for c in cases),
        "elapsed_seconds": round(time.perf_counter() - started, 3),
        "cases": cases,
    }
    destination = Path(__file__).with_suffix(".json")
    destination.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k != "cases"}, indent=2))
    print(f"Report: {destination.name}")


if __name__ == "__main__":
    main()
