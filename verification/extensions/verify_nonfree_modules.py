#!/usr/bin/env python3
"""Finite audits for nonfree-module extensions of the RankSDP framework.

Checks exact projection laws, conditional rank-sphere fiber counts, and a
generic Hall restriction criterion for unequal squarefree CRT component ranks.
This is a proof-component audit, not an implementation of the reduction.
The elementary subspace routines follow the preceding module verifier.
This file is standalone and requires only NumPy.
"""
from __future__ import annotations

import itertools
import json
import math
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
def gaussian(q, n, k):
    if k < 0 or k > n:
        return 0
    return (math.prod(q ** (n - i) - 1 for i in range(k))
            // math.prod(q ** (k - i) - 1 for i in range(k)))


def row_key(rows, q):
    a = np.asarray(rows, dtype=np.int64).copy() % q
    pivot_row = 0
    for col in range(a.shape[1]):
        pivot = next((j for j in range(pivot_row, len(a)) if a[j, col]), None)
        if pivot is None:
            continue
        a[[pivot_row, pivot]] = a[[pivot, pivot_row]]
        a[pivot_row] = a[pivot_row] * pow(int(a[pivot_row, col]), -1, q) % q
        for j in range(len(a)):
            if j != pivot_row:
                a[j] = (a[j] - a[j, col] * a[pivot_row]) % q
        pivot_row += 1
        if pivot_row == len(a):
            break
    return tuple(tuple(map(int, row)) for row in a[:pivot_row])


def rank_mod(rows, q):
    return len(row_key(rows, q))


def subspaces(q, n, d):
    for pivots in itertools.combinations(range(n), d):
        cells = [(i, j) for i, pivot in enumerate(pivots)
                 for j in range(pivot + 1, n) if j not in pivots]
        for entries in itertools.product(range(q), repeat=len(cells)):
            a = np.zeros((d, n), dtype=np.int64)
            for i, pivot in enumerate(pivots):
                a[i, pivot] = 1
            for (i, j), value in zip(cells, entries):
                a[i, j] = value
            yield a


class Field4:
    order = 4

    def __init__(self):
        self.mul_table = np.zeros((4, 4), dtype=np.int64)
        for a in range(4):
            for b in range(4):
                product = ((a & 1) * b) ^ (((a >> 1) * b) << 1)
                if product & 4:
                    product ^= 7
                self.mul_table[a, b] = product


def projection_checks():
    records = []
    total = 0
    for n in range(2, 7):
        for active in range(1, n + 1):
            for a in range(1, min(active, 3) + 1):
                images = Counter()
                bad = count = 0
                for basis in subspaces(2, n, a):
                    count += 1
                    image = basis[:, :active]
                    if rank_mod(image, 2) < a:
                        bad += 1
                    else:
                        images[row_key(image, 2)] += 1
                assert count == gaussian(2, n, a)
                multiplicity = 2 ** (a * (n - active))
                assert len(images) == gaussian(2, active, a)
                assert set(images.values()) == {multiplicity}
                exact = 1 - Fraction(multiplicity * gaussian(2, active, a), count)
                union_bound = Fraction((2 ** a - 1) * (2 ** (n - active) - 1), 2 ** n - 1)
                assert Fraction(bad, count) == exact
                assert exact <= union_bound
                records.append({"n": n, "active_length": active, "a": a,
                                "subspaces": count, "bad": bad,
                                "image_multiplicity": multiplicity})
                total += count
    return {"cases": records, "subspaces_checked": total}


def binary_rank(columns):
    pivots = {}
    for column in columns:
        x = column
        while x:
            bit = x.bit_length() - 1
            if bit in pivots:
                x ^= pivots[bit]
            else:
                pivots[bit] = x
                break
    return len(pivots)


def sphere_count(q, rows, columns, rank):
    return gaussian(q, columns, rank) * math.prod(q ** rows - q ** i for i in range(rank))


def fiber_checks():
    records = []
    for m, n, active, ell in [(3, 3, 2, 1), (4, 4, 3, 2), (4, 4, 2, 1), (4, 4, 2, 2)]:
        inactive = n - active
        r = n - ell
        fibers = Counter()
        total = 0
        for columns in itertools.product(range(2 ** m), repeat=n):
            if binary_rank(columns) != r:
                continue
            total += 1
            tail = columns[active:]
            if binary_rank(tail) == inactive:
                fibers[tail] += 1
        expected_fiber = (2 ** (inactive * active)
                          * sphere_count(2, m - inactive, active, active - ell))
        assert total == sphere_count(2, m, n, r)
        assert set(fibers.values()) == {expected_fiber}
        expected_tail_count = math.prod(2 ** m - 2 ** i for i in range(inactive))
        assert len(fibers) == expected_tail_count
        delta = 1 - Fraction(2 ** (ell * inactive) * gaussian(2, active, ell),
                             gaussian(2, n, ell))
        assert Fraction(sum(fibers.values()), total) == 1 - delta
        records.append({"m": m, "n": n, "active_length": active, "ell": ell,
                        "rank_sphere_size": total, "full_rank_tail_count": len(fibers),
                        "constant_conditional_fiber_size": expected_fiber,
                        "bad_tail_fraction": str(delta)})
    return records


def all_full_column_ranks(field, matrices):
    count, rows, columns = matrices.shape
    answer = np.zeros(count, dtype=bool)
    for selected in itertools.combinations(range(rows), columns):
        determinant = np.zeros(count, dtype=np.int64)
        for permutation in itertools.permutations(range(columns)):
            product = np.ones(count, dtype=np.int64)
            for i, j in enumerate(permutation):
                product = field.mul_table[product, matrices[:, selected[i], j]]
            determinant ^= product
        answer |= determinant != 0
    return answer


def component_generators(field, degree_ranks, s=2):
    dimension = sum(d * t for d, t in degree_ranks)
    length = s * sum(d for d, t in degree_ranks)
    values = np.asarray(list(itertools.product(range(field.order), repeat=s * dimension)), dtype=np.int64)
    family = np.zeros((len(values), dimension, length), dtype=np.int64)
    row = col = cursor = 0
    blocks = []
    for degree, rank in degree_ranks:
        blocks.append((col, col + s * degree, degree * rank))
        for a in range(rank):
            for b in range(s):
                coefficient = values[:, cursor:cursor + degree]
                cursor += degree
                if degree == 1:
                    family[:, row + a, col + b] = coefficient[:, 0]
                elif degree == 2:
                    # Multiplication in K[X]/(X^2+X+1), including K=F_4,
                    # where this irreducible base-field polynomial splits.
                    u, v = coefficient[:, 0], coefficient[:, 1]
                    family[:, row + 2*a, col + 2*b] = u
                    family[:, row + 2*a, col + 2*b + 1] = v
                    family[:, row + 2*a + 1, col + 2*b] = v
                    family[:, row + 2*a + 1, col + 2*b + 1] = u ^ v
                else:
                    raise AssertionError("Only degrees one and two are used in this finite audit")
        row += degree * rank
        col += s * degree
    assert cursor == s * dimension
    return family, blocks


def hall_checks():
    field = Field4()
    records = []
    for name, pattern in [
        ("split_inactive", [(1, 1), (1, 0)]),
        ("split_unequal_positive", [(1, 1), (1, 2)]),
        ("mixed_active_quadratic", [(1, 0), (2, 1)]),
    ]:
        family, blocks = component_generators(field, pattern)
        size, k, n = family.shape
        conditioned = all_full_column_ranks(field, family.transpose(0, 2, 1))
        zeta = Fraction(int(conditioned.sum()), size)
        assert zeta > 0
        rows = []
        for c in range(1, k + 1):
            spaces = good_count = impossible = maximum_failures = 0
            for basis in subspaces(2, n, c):
                spaces += 1
                good = True
                for mask in range(1 << len(blocks)):
                    capacity = sum(blocks[i][2] for i in range(len(blocks)) if mask & (1 << i))
                    complement = [j for i, (lo, hi, _) in enumerate(blocks)
                                  if not mask & (1 << i) for j in range(lo, hi)]
                    intersection = c - rank_mod(basis[:, complement], 2)
                    if intersection > capacity:
                        good = False
                        break
                image = np.zeros((size, k, c), dtype=np.int64)
                for j in range(c):
                    indices = np.flatnonzero(basis[j])
                    image[:, :, j] = np.bitwise_xor.reduce(family[:, :, indices], axis=2)
                nonsingular = all_full_column_ranks(field, image)
                assert bool(nonsingular.any()) == good
                if good:
                    good_count += 1
                    failures = int((~nonsingular).sum())
                    maximum_failures = max(maximum_failures, failures)
                    assert Fraction(failures, size) <= Fraction(c, field.order)
                    conditioned_failures = int((conditioned & ~nonsingular).sum())
                    assert Fraction(conditioned_failures, int(conditioned.sum())) <= Fraction(c, field.order) / zeta
                else:
                    impossible += 1
                    assert not nonsingular.any()
            assert spaces == gaussian(2, n, c)
            rows.append({"c": c, "subspaces": spaces, "admissible": good_count,
                         "structurally_impossible": impossible,
                         "generator_restrictions": size * spaces,
                         "maximum_failure_numerator": maximum_failures,
                         "failure_denominator": size})
        records.append({"case": name, "base_factor_degrees_and_ranks": pattern,
                        "n": n, "k": k, "generator_count": size,
                        "full_module_rank_fraction": str(zeta), "checks": rows})
    return records


def heterogeneous_hash_checks():
    """Unequal local ranks (1,2), with one field or repeated-root component."""
    field = Field4()
    records = []
    for e in (1, 2):
        n, k = 2 * e + 2, e + 2
        universe = np.asarray(list(itertools.product(range(4), repeat=n)), dtype=np.int64)
        parameters = np.asarray(list(itertools.product(range(4), repeat=e)), dtype=np.int64)
        images = np.zeros((len(parameters), len(universe)), dtype=np.int64)
        for a, coefficients in enumerate(parameters):
            if e == 1:
                images[a] = universe[:, 1] ^ field.mul_table[universe[:, 0], coefficients[0]]
            else:
                low = universe[:, 2] ^ field.mul_table[universe[:, 0], coefficients[0]]
                high = (universe[:, 3] ^ field.mul_table[universe[:, 0], coefficients[1]]
                        ^ field.mul_table[universe[:, 1], coefficients[0]])
                images[a] = low + 4 * high
        for j, value in enumerate(universe):
            if value[0]:
                ideal_size, member = 4 ** e, True
            elif e == 2 and value[1]:
                ideal_size, member = 4, value[2] == 0
            else:
                ideal_size, member = 1, not any(value[e:2*e])
            predicted = Fraction(1, ideal_size) if member else Fraction(0)
            assert Fraction(int((images[:, j] == 0).sum()), len(parameters)) == predicted
        # Primary-component ranks are (1,2), so ideal sizes in component 1
        # are raised to the first power and those in component 2 to the second.
        stratified_sum = sum(4 ** j for j in range(e + 1)) * (1 + 4 ** 2) - 4 ** k
        output_size = 4 ** (n - k)
        spheres = []
        ranks = [min(2, len(set(map(int, value)) - {0})) for value in universe]
        for r in (0, 1, 2):
            indices = np.asarray([i for i, rank in enumerate(ranks) if rank == r])
            size = len(indices)
            total_squared_counts = 0
            total_l1 = 0
            for image in images:
                counts = np.bincount(image[indices], minlength=output_size)
                total_squared_counts += sum(int(c) ** 2 for c in counts)
                total_l1 += sum(abs(output_size * int(c) - size) for c in counts)
            collision = Fraction(total_squared_counts, len(parameters) * size * size)
            assert collision <= Fraction(1, output_size) + Fraction(stratified_sum, size)
            tv = Fraction(total_l1, 2 * len(parameters) * size * output_size)
            assert 4 * tv * tv <= Fraction(output_size * stratified_sum, size)
            spheres.append({"rank": r, "source_size": size, "average_collision": str(collision),
                            "joint_total_variation": str(tv)})
        records.append({"primary_moduli": ["X" if e == 1 else "X^2", "X+1"],
                        "primary_ranks": [1, 2], "s": 2, "n": n, "k": k,
                        "ideal_stratified_sum": stratified_sum,
                        "pointwise_collision_checks": len(universe), "sphere_checks": spheres})
    return records


def smith_orbit_checks():
    """Uniform GL_2 orbits for genuinely mixed annihilator lengths."""
    records = []
    for exponent, shorter in [(2, 1), (3, 1), (3, 2)]:
        order = 2 ** exponent
        mask = order - 1
        def multiply(a, b):
            answer = 0
            while b:
                if b & 1:
                    answer ^= a
                a <<= 1
                b >>= 1
            return answer & mask
        def valuation(a):
            return exponent if a == 0 else (a & -a).bit_length() - 1
        canonical = [(x, y) for x in range(order)
                     for y in range(order) if y % 2 ** (exponent - shorter) == 0]
        membership = Counter()
        codes = Counter()
        matrices = 0
        for a, b, c, d in itertools.product(range(order), repeat=4):
            if not ((multiply(a, d) ^ multiply(b, c)) & 1):
                continue
            matrices += 1
            code = frozenset((multiply(x, a) ^ multiply(y, c))
                             + order * (multiply(x, b) ^ multiply(y, d))
                             for x, y in canonical)
            assert len(code) == len(canonical)
            codes[tuple(sorted(code))] += 1
            membership.update(code)
        assert matrices == 6 * 2 ** (4 * (exponent - 1))
        assert len(set(codes.values())) == 1
        ambient_type = Counter(min(valuation(x), valuation(y))
                               for x, y in itertools.product(range(order), repeat=2))
        module_type = Counter(min(valuation(x), valuation(y)) for x, y in canonical)
        type_laws = []
        for v in range(exponent + 1):
            probability = Fraction(module_type[v], ambient_type[v])
            for x, y in itertools.product(range(order), repeat=2):
                if min(valuation(x), valuation(y)) == v:
                    assert Fraction(membership[x + order*y], matrices) == probability
            ideal_size = 2 ** (exponent - v)
            intersection_size = 2 ** (min(exponent, exponent-v) + min(shorter, exponent-v))
            if v == 0:
                assert probability <= Fraction(len(canonical), order ** 2)
            else:
                assert probability <= Fraction(4, 3) * Fraction(intersection_size, ideal_size ** 2)
            type_laws.append({"valuation": v, "membership_probability": str(probability),
                              "canonical_intersection_size": intersection_size})
        weighted_sum = sum(2 ** (min(exponent, exponent-v) + min(shorter, exponent-v))
                           for v in range(1, exponent + 1))
        assert weighted_sum <= exponent * 2 ** (exponent + shorter - 1)
        records.append({"ring": f"F_2[X]/(X^{exponent})", "s": 2,
                        "annihilator_lengths": [exponent, shorter],
                        "group_elements": matrices, "distinct_module_codes": len(codes),
                        "uniform_orbit_fiber_size": next(iter(codes.values())),
                        "pointwise_membership_checks": order ** 2,
                        "proper_ideal_intersection_sum": weighted_sum,
                        "type_laws": type_laws})
    return records


def main():
    report = {"status": "all finite assertions passed", "q": 2,
              "projection": projection_checks(), "conditional_rank_sphere": fiber_checks(),
              "unequal_crt_rank_hall": hall_checks(),
              "heterogeneous_primary_hashing": heterogeneous_hash_checks(),
              "mixed_smith_uniform_orbits": smith_orbit_checks()}
    target = HERE / "verify_nonfree_modules.json"
    target.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"status": report["status"],
                      "projection_subspaces": report["projection"]["subspaces_checked"],
                      "hall_generator_restrictions": sum(x["generator_restrictions"] for item in report["unequal_crt_rank_hall"] for x in item["checks"]),
                      "report": str(target)}, indent=2))


if __name__ == "__main__":
    main()
