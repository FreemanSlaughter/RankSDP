#!/usr/bin/env python3
"""Exact rational checks for the fixed-k Fourier/interpolation reduction.

These finite checks supplement the proofs. They are not substitutes for them.
Run from any directory. The JSON report is written beside this script.
"""

from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import json
import time


@lru_cache(None)
def gaussian(n, k, q):
    if k < 0 or k > n:
        return 0
    if k == 0 or k == n:
        return 1
    return gaussian(n - 1, k - 1, q) + q ** k * gaussian(n - 1, k, q)


def poly_add(a, b):
    c = [F(0)] * max(len(a), len(b))
    for i, x in enumerate(a):
        c[i] += x
    for i, x in enumerate(b):
        c[i] += x
    while len(c) > 1 and c[-1] == 0:
        c.pop()
    return c


def poly_mul(a, b):
    c = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


def poly_eval(a, x):
    result = F(0)
    for c in reversed(a):
        result = result * x + c
    return result


def poly_remainder(a, b):
    out = list(a)
    while len(out) >= len(b):
        lead = out[-1] / b[-1]
        offset = len(out) - len(b)
        for i, c in enumerate(b):
            out[offset + i] -= lead * c
        while out and out[-1] == 0:
            out.pop()
    return out


def poly_inverse_interpolant(nodes, values):
    """Newton interpolation, retaining its exact divided differences."""
    differences = list(values)
    newton_coefficients = [differences[0]]
    for order in range(1, len(nodes)):
        differences = [
            (differences[i + 1] - differences[i])
            / (nodes[i + order] - nodes[i])
            for i in range(len(nodes) - order)
        ]
        newton_coefficients.append(differences[0])
    result = [F(0)]
    basis = [F(1)]
    for j, coefficient in enumerate(newton_coefficients):
        result = poly_add(result, [coefficient * c for c in basis])
        basis = poly_mul(basis, [-nodes[j], F(1)])
    return result, newton_coefficients


def row_step(row, q):
    """Multiply a row distribution by the codimension Markov matrix."""
    out = [F(0)] * len(row)
    out[0] += row[0]
    for d in range(1, len(row)):
        diagonal = F(1, q ** d)
        out[d] += row[d] * diagonal
        out[d - 1] += row[d] * (1 - diagonal)
    return out


def operator_row(coefficients, start, q):
    row = [F(0)] * (start + 1)
    row[start] = F(1)
    out = [F(0)] * (start + 1)
    powers = []
    for coefficient in coefficients:
        powers.append(row)
        out = [x + coefficient * y for x, y in zip(out, row)]
        row = row_step(row, q)
    return out, powers


def ceil_log_q(value, q):
    exponent = 0
    power = 1
    while power < value:
        exponent += 1
        power *= q
    return exponent


def rational_string(x):
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def rank_map_count(domain_dimension, target_dimension, rank, q):
    """Count linear maps of a fixed rank over F_q."""
    if rank > min(domain_dimension, target_dimension):
        return 0
    result = gaussian(target_dimension, rank, q)
    for i in range(rank):
        result *= q ** domain_dimension - q ** i
    return result


def verify_case(q, k, ell):
    h = ell - k
    filter_coefficients = [F(1)]
    for i in range(k):
        filter_coefficients = poly_mul(filter_coefficients, [F(1), F(-q ** i)])
    expected_filter = [
        F((-1) ** a * q ** (a * (a - 1) // 2) * gaussian(k, a, q))
        for a in range(k + 1)
    ]
    assert filter_coefficients == expected_filter
    A = sum(map(abs, filter_coefficients))
    R = A / 2
    assert sum(filter_coefficients) == 0
    assert sum(c for c in filter_coefficients if c > 0) == R
    assert -sum(c for c in filter_coefficients if c < 0) == R

    # Subspace-kernel Mobius identity and rank-orbit projection check.
    for d in range(k + 1):
        mobius_sum = sum(
            gaussian(d, a, q) * (-1) ** a * q ** (a * (a - 1) // 2)
            for a in range(d + 1)
        )
        assert mobius_sum == int(d == 0)
    for frequency_rank in range(k + 1):
        projected_count = sum(
            filter_coefficients[a]
            * rank_map_count(k - a, ell, frequency_rank, q)
            for a in range(k + 1)
        )
        target_count = rank_map_count(k, ell, k, q) if frequency_rank == k else 0
        assert projected_count == target_count

    # Reciprocal power-series coefficients and the exact old telescope.
    inverse_coefficients = [F(gaussian(j + k - 1, k - 1, q)) for j in range(ell + k + 1)]
    for degree in range(len(inverse_coefficients)):
        convolution = sum(
            filter_coefficients[a] * inverse_coefficients[degree - a]
            for a in range(min(k, degree) + 1)
        )
        assert convolution == int(degree == 0)
    for cutoff in (1, h, ell):
        truncated = poly_mul(inverse_coefficients[:cutoff], filter_coefficients)
        assert truncated[0] == 1
        assert all(c == 0 for c in truncated[1:cutoff])
        assert sum(truncated[cutoff:]) == -1
        assert sum(map(abs, truncated[cutoff:])) <= k * A * inverse_coefficients[cutoff - 1]

    nodes = [F(1, q ** (k + i)) for i in range(1, h + 1)]
    values = [1 / poly_eval(filter_coefficients, x) for x in nodes]
    interpolant, divided_differences = poly_inverse_interpolant(nodes, values)
    for j, coefficient in enumerate(divided_differences):
        chi = F(1)
        for b in range(2, k + j + 2):
            chi *= 1 - F(1, q ** b)
        assert coefficient == gaussian(j + k - 1, k - 1, q) / chi
    assert len(interpolant) <= h
    assert all(poly_eval(interpolant, x) == y for x, y in zip(nodes, values))
    combined = poly_mul(interpolant, filter_coefficients)
    annihilator = [F(1)]
    for x in nodes:
        annihilator = poly_mul(annihilator, [-x, F(1)])
    assert not poly_remainder(poly_add(combined, [F(-1)]), annihilator)

    Z = sum(map(abs, interpolant))
    assert Z > 1
    geometric_sum = sum(q ** ((k - 1) * j) for j in range(h))
    assert Z <= 64 * geometric_sum
    assert all(0 < coefficient <= 16 * q ** ((k - 1) * j)
               for j, coefficient in enumerate(divided_differences))
    assert A <= 8 * q ** (k * (k - 1) // 2)
    assert gaussian(ell, k, q) <= 4 * q ** (k * (ell - k))

    # Check the full high-state matrix identity, not just its starting row.
    for start in range(k + 1, ell + 1):
        image_row, _ = operator_row(combined, start, q)
        assert all(image_row[d] == int(d == start) for d in range(k + 1, start + 1))
    image_row, powers = operator_row(combined, ell, q)
    Xi = sum(abs(c) for c in combined[h:])
    assert Xi <= A * Z
    assert all(all(row[d] == 0 for d in range(k + 1)) for row in powers[:h])
    assert sum(abs(image_row[d]) for d in range(k + 1)) <= Xi
    assert sum(image_row[d] for d in range(k + 1)) == -1
    if h == 1:
        chi = poly_eval(filter_coefficients, nodes[0])
        assert Z == 1 / chi
        assert Xi == (A - 1) / chi

    budget_count = 0
    largest_budget_ratio = F(0)
    for n in sorted(set((ell + 1, 2 * ell + 1, 64))):
        for epsilon in (F(1), F(1, 10), F(1, 1000)):
            extension_margin = ceil_log_q(64 * R * Z / epsilon, q)
            m = max(n, k * (ell - k)) + extension_margin
            gamma = F(1, q ** extension_margin)
            assert gamma <= epsilon / (64 * R * Z)
            r = n - ell
            full_rank_probability = F(1)
            for i in range(r):
                full_rank_probability *= 1 - F(1, q ** (m - i))
            d_r = 1 - full_rank_probability
            eta = F(4, q ** m)
            beta = F(4 * gaussian(ell, k, q), q ** m)
            assert d_r <= gamma
            assert eta <= 4 * gamma
            assert beta <= 16 * gamma
            budget = d_r * (1 + A * Z) + Xi * eta + R * Z * beta
            coarse_budget = 27 * R * Z * gamma
            assert budget <= coarse_budget <= F(27, 64) * epsilon < epsilon / 2
            largest_budget_ratio = max(largest_budget_ratio, budget / epsilon)
            budget_count += 1

    return {
        "q": q,
        "k": k,
        "ell": ell,
        "prefix_count": h,
        "interpolant_degree": len(interpolant) - 1,
        "interpolant_coefficients": [rational_string(c) for c in interpolant],
        "Z": rational_string(Z),
        "Xi": rational_string(Xi),
        "R": rational_string(R),
        "Z_bound_64_geometric_sum": 64 * geometric_sum,
        "budget_checks": budget_count,
        "largest_budget_over_epsilon": float(largest_budget_ratio),
        "passed": True,
    }


def main():
    start = time.monotonic()
    cases = [verify_case(q, k, ell)
             for q in (2, 3, 4, 5)
             for k in range(1, 7)
             for ell in range(k + 1, 13)]
    report = {
        "arithmetic": "exact fractions and integers, except timing and summary ratio display",
        "status": "all assertions passed",
        "q_values": [2, 3, 4, 5],
        "k_values": list(range(1, 7)),
        "ell_range": "k+1 through 12 inclusive",
        "case_count": len(cases),
        "budget_check_count": sum(c["budget_checks"] for c in cases),
        "checks": [
            "q-binomial filter factorization and coefficient masses",
            "subspace Mobius cancellation and full-rank orbit projection",
            "Gaussian reciprocal-series coefficients and finite telescope",
            "exact rational inverse interpolation and annihilator divisibility",
            "closed Newton coefficients equal Gaussian coefficients divided by chi_(k+j)",
            "Q(M)P_k(M)=I on every high-state matrix row",
            "Z <= 64 times the inverse-weight geometric sum",
            "low-state residual begins at power ell-k and is bounded by Xi <= A Z",
            "minimal-deficit Xi=(A-1)/chi consistency",
            "gamma sufficient for full finite budget at 3 n values and 3 advantages",
        ],
        "elapsed_seconds": time.monotonic() - start,
        "cases": cases,
    }
    output = Path(__file__).with_suffix(".json")
    output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({k: v for k, v in report.items() if k != "cases"}, indent=2))
    print(f"Report: {output}")


if __name__ == "__main__":
    main()
