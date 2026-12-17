#!/usr/bin/env python3
"""Exhaustive tiny-instance audit of quotient-ring module geometry.

This standalone script needs Python and NumPy, but no local helper modules.
It checks three monic quadratic moduli over F_2, including a repeated root.
It verifies component identities and exact finite probability inequalities.
It does not implement, benchmark, or prove the full search-to-decision reduction.
The hashing and restriction lemmas do not require the final theorem's m >= n.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
def vectors(q: int, n: int) -> np.ndarray:
    return np.asarray(list(itertools.product(range(q), repeat=n)), dtype=np.int64)

def rank_mod(a, q: int) -> int:
    a = np.asarray(a, dtype=np.int64).copy() % q
    row = 0
    for col in range(a.shape[1]):
        pivot = next((i for i in range(row, a.shape[0]) if a[i, col]), None)
        if pivot is None:
            continue
        a[[row, pivot]] = a[[pivot, row]]
        a[row] = (a[row] * pow(int(a[row, col]), -1, q)) % q
        for i in range(a.shape[0]):
            if i != row:
                a[i] = (a[i] - a[i, col] * a[row]) % q
        row += 1
        if row == a.shape[0]:
            break
    return row

def gaussian(q: int, n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    num = math.prod(q ** (n - i) - 1 for i in range(k))
    den = math.prod(q ** (k - i) - 1 for i in range(k))
    return num // den

class Field:
    """Tiny prime-base extension fields, with a deterministically found modulus."""

    def __init__(self, p: int, m: int):
        self.p, self.m, self.order = p, m, p ** m
        self.digits = np.asarray([[i // p ** j % p for j in range(m)]
                                 for i in range(self.order)], dtype=np.int64)
        self.modulus = self._find_modulus()
        self.add_table = np.empty((self.order, self.order), dtype=np.int64)
        self.mul_table = np.empty_like(self.add_table)
        for a in range(self.order):
            for b in range(self.order):
                self.add_table[a, b] = self.encode((self.digits[a] + self.digits[b]) % p)
                product = np.convolve(self.digits[a], self.digits[b]) % p
                self.mul_table[a, b] = self.encode(self._remainder(product, self.modulus))
        self.neg_table = np.asarray([self.encode((-d) % p) for d in self.digits])
        self.inv_table = np.zeros(self.order, dtype=np.int64)
        for a in range(1, self.order):
            inverse = np.flatnonzero(self.mul_table[a] == 1)
            assert len(inverse) == 1
            self.inv_table[a] = inverse[0]

    def encode(self, digits) -> int:
        return sum(int(c) * self.p ** i for i, c in enumerate(digits))

    def _remainder(self, a, f):
        a = list(map(int, a))
        while len(a) >= len(f):
            coefficient = a[-1] % self.p
            offset = len(a) - len(f)
            for j, c in enumerate(f):
                a[offset + j] = (a[offset + j] - coefficient * c) % self.p
            a.pop()
        return a + [0] * (self.m - len(a))

    def _find_modulus(self):
        for low in itertools.product(range(self.p), repeat=self.m):
            if low[0] == 0:
                continue
            f = list(low) + [1]
            irreducible = True
            for degree in range(1, self.m // 2 + 1):
                for factor_low in itertools.product(range(self.p), repeat=degree):
                    factor = list(factor_low) + [1]
                    if not any(self._remainder(f, factor)):
                        irreducible = False
                        break
                if not irreducible:
                    break
            if irreducible:
                return f
        raise AssertionError("No irreducible modulus found")

    def add(self, a, b):
        return self.add_table[a, b]

    def mul(self, a, b):
        return self.mul_table[a, b]

    def sub(self, a, b):
        return self.add_table[a, self.neg_table[b]]

    def dot(self, a, b):
        answer = 0
        for x, y in zip(a, b):
            answer = self.add(answer, self.mul(x, y))
        return int(answer)

    def det(self, matrix):
        return self.sub(self.mul(matrix[0, 0], matrix[1, 1]),
                        self.mul(matrix[0, 1], matrix[1, 0]))

    def rank_two(self, g):
        return any(self.det(g[:, [i, j]]) != 0
                   for i in range(g.shape[1]) for j in range(i + 1, g.shape[1]))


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


def subspaces(q, n, d):
    """Enumerate exactly one RREF basis for every d-subspace."""
    for pivots in itertools.combinations(range(n), d):
        cells = [(i, j) for i, p in enumerate(pivots)
                 for j in range(p + 1, n) if j not in pivots]
        for entries in itertools.product(range(q), repeat=len(cells)):
            a = np.zeros((d, n), dtype=np.int64)
            for i, pivot in enumerate(pivots):
                a[i, pivot] = 1
            for (i, j), value in zip(cells, entries):
                a[i, j] = value
            yield a


def polynomial_remainder_binary(value, modulus):
    degree = modulus.bit_length() - 1
    while value and value.bit_length() - 1 >= degree:
        value ^= modulus << (value.bit_length() - 1 - degree)
    return value


def polynomial_product_binary(a, b):
    result = 0
    while b:
        if b & 1:
            result ^= a
        a <<= 1
        b >>= 1
    return result


def field_matmul(field, a, b):
    a, b = np.asarray(a, dtype=np.int64), np.asarray(b, dtype=np.int64)
    assert a.ndim == b.ndim == 2 and a.shape[1] == b.shape[0]
    result = np.zeros((a.shape[0], b.shape[1]), dtype=np.int64)
    for i in range(a.shape[0]):
        for j in range(b.shape[1]):
            result[i, j] = field.dot(a[i], b[:, j])
    return result


def field_rank(field, matrix):
    a = np.asarray(matrix, dtype=np.int64).copy()
    row = 0
    for col in range(a.shape[1]):
        pivot = next((i for i in range(row, a.shape[0]) if a[i, col]), None)
        if pivot is None:
            continue
        a[[row, pivot]] = a[[pivot, row]]
        a[row] = field.mul(a[row], field.inv_table[a[row, col]])
        for i in range(a.shape[0]):
            if i != row and a[i, col]:
                a[i] = field.sub(a[i], field.mul(a[i, col], a[row]))
        row += 1
        if row == a.shape[0]:
            break
    return row


class QuadraticRing:
    """K[X]/(X^2 + f1 X + f0), with coefficient columns (1,X)."""

    def __init__(self, field, f0, f1):
        assert field.p == 2 and f0 in (0, 1) and f1 in (0, 1)
        self.field, self.f0, self.f1 = field, f0, f1
        self.order = field.order ** 2
        self.digits = np.asarray([(a % field.order, a // field.order)
                                 for a in range(self.order)], dtype=np.int64)
        self.mul_table = np.zeros((self.order, self.order), dtype=np.int64)
        self.matrices = []
        for a0, a1 in self.digits:
            self.matrices.append(np.asarray([
                [a0, field.mul(f0, a1)],
                [a1, field.add(a0, field.mul(f1, a1))]], dtype=np.int64))
        for a in range(self.order):
            for b in range(self.order):
                self.mul_table[a, b] = self.encode([
                    field.dot(row, self.digits[b]) for row in self.matrices[a]])
        self.J = np.asarray([[0, 1], [1, f1]], dtype=np.int64)
        self.Jinv = np.asarray([[f1, 1], [1, 0]], dtype=np.int64)

    def encode(self, coefficients):
        return int(coefficients[0]) + self.field.order * int(coefficients[1])

    def add(self, a, b):
        # Each coefficient is represented in a binary polynomial basis.
        return int(a) ^ int(b)

    def sub(self, a, b):
        return self.add(a, b)

    def mul(self, a, b):
        return int(self.mul_table[a, b])

    def expanded_column_generator(self, a):
        return np.hstack((np.eye(2, dtype=np.int64), self.matrices[a]))

    def expanded_row_generator(self, a):
        return np.hstack((np.eye(2, dtype=np.int64), self.matrices[a].T))


MODULI = (
    {"name": "X^2+X+1", "kind_over_F2": "irreducible", "coefficients": (1, 1),
     "distinct_factors_binary": (0b111,), "multiplicities": (1,)},
    {"name": "X^2+1", "kind_over_F2": "repeated", "coefficients": (1, 0),
     "distinct_factors_binary": (0b11,), "multiplicities": (2,)},
    {"name": "X^2+X", "kind_over_F2": "split", "coefficients": (0, 1),
     "distinct_factors_binary": (0b10, 0b11), "multiplicities": (1, 1)},
)


def residue_vector(base_vector, factor):
    degree = factor.bit_length() - 1
    result = []
    for offset in (0, 2):
        value = int(base_vector[offset]) + 2 * int(base_vector[offset + 1])
        remainder = polynomial_remainder_binary(value, factor)
        result.extend((remainder >> j) & 1 for j in range(degree))
    return tuple(result)


def nonzero_span_vectors(basis):
    for coefficients in itertools.product((0, 1), repeat=len(basis)):
        if any(coefficients):
            yield np.asarray(coefficients, dtype=np.int64) @ basis % 2


def rho_exact(c, spec):
    return (2 ** c - 1) * sum((
        Fraction(2 ** (4 - 2 * (factor.bit_length() - 1)) - 1, 2 ** 4 - 1)
        for factor in spec["distinct_factors_binary"]), Fraction(0))


def structural_subspaces(spec):
    output = []
    details = []
    for c in range(3):
        bases = list(subspaces(2, 4, c))
        assert len(bases) == gaussian(2, 4, c)
        bad_count = 0
        total_incidence = 0
        individual_incidence = [0] * len(spec["distinct_factors_binary"])
        for basis in bases:
            injective = True
            for i, factor in enumerate(spec["distinct_factors_binary"]):
                image = np.asarray([residue_vector(row, factor) for row in basis],
                                   dtype=np.int64).reshape(c, -1 if c else 2 * (factor.bit_length() - 1))
                injective = injective and (rank_mod(image, 2) == c)
                incidence = sum(not any(residue_vector(v, factor))
                                for v in nonzero_span_vectors(basis))
                total_incidence += incidence
                individual_incidence[i] += incidence
            bad_count += int(not injective)
            details.append({"dimension": c, "basis": basis, "residue_injective": injective})
        rho = rho_exact(c, spec)
        bad_probability = Fraction(bad_count, len(bases))
        assert Fraction(total_incidence, len(bases)) == rho
        assert bad_probability <= min(Fraction(1), rho)
        for factor, incidence in zip(spec["distinct_factors_binary"], individual_incidence):
            degree = factor.bit_length() - 1
            expected = Fraction((2 ** c - 1) * (2 ** (4 - 2 * degree) - 1), 15)
            assert Fraction(incidence, len(bases)) == expected
        output.append({
            "dimension": c, "subspaces": len(bases),
            "residue_injective_subspaces": len(bases) - bad_count,
            "residue_failure_probability": str(bad_probability),
            "rho_formula": str(rho), "measured_incidence_average": str(rho),
            "individual_factor_incidence_totals": individual_incidence,
        })
    return details, output


def frobenius_pairing_check(ring):
    field = ring.field
    identity = np.eye(2, dtype=np.int64)
    assert field_rank(field, ring.J) == 2
    assert np.array_equal(field_matmul(field, ring.J, ring.Jinv), identity)
    J2inv = np.zeros((4, 4), dtype=np.int64)
    J2inv[:2, :2] = J2inv[2:, 2:] = ring.Jinv
    bilinear_checks = 0
    matrix_checks = 0
    orientation_checks = 0
    for a in range(ring.order):
        Ma = ring.matrices[a]
        assert np.array_equal(field_matmul(field, Ma.T, ring.J),
                              field_matmul(field, ring.J, Ma))
        matrix_checks += 1
        converted = field_matmul(field, field_matmul(
            field, ring.J, ring.expanded_column_generator(a)), J2inv)
        assert np.array_equal(converted, ring.expanded_row_generator(a))
        orientation_checks += 1
        for b in range(ring.order):
            ab = ring.mul(a, b)
            actual = int(ring.digits[ab, 1])
            paired = field.dot(ring.digits[a], field_matmul(
                field, ring.J, ring.digits[b].reshape(2, 1)).reshape(2))
            assert actual == paired
            bilinear_checks += 1
    return {"extension_degree": field.m, "Q": field.order,
            "J": ring.J.tolist(), "J_inverse": ring.Jinv.tolist(),
            "bilinear_pairing_checks": bilinear_checks,
            "multiplication_adjoint_checks": matrix_checks,
            "row_column_orientation_checks": orientation_checks}


def restriction_checks(spec, details, fields):
    base_ring = QuadraticRing(fields[1], *spec["coefficients"])
    base_tests, witnesses = 0, 0
    for item in details:
        basis, c = item["basis"], item["dimension"]
        successful = []
        for a in range(base_ring.order):
            restricted = field_matmul(fields[1], base_ring.expanded_column_generator(a), basis.T)
            if field_rank(fields[1], restricted) == c:
                successful.append(a)
            base_tests += 1
        item["successful_base_specializations"] = successful
        if item["residue_injective"]:
            assert successful, (spec["name"], basis)
            # Existence at a base-field point certifies a nonzero rank minor.
            a = successful[0]
            restricted = field_matmul(fields[1], base_ring.expanded_column_generator(a), basis.T)
            if c == 0:
                minor_value = 1
            elif c == 1:
                minor_value = next(int(x) for x in restricted[:, 0] if x)
            else:
                minor_value = int(fields[1].det(restricted))
            assert minor_value != 0
            item["minor_witness"] = a
            witnesses += 1
    records = []
    tests, schwartz_bounds = 0, 0
    for m in (2, 3):
        field = fields[m]
        ring = QuadraticRing(field, *spec["coefficients"])
        for c in range(3):
            items = [item for item in details if item["dimension"] == c]
            failures_all, failures_good, good_count = 0, 0, 0
            maximum_good = Fraction(0)
            all_generator_failures = 0
            for item in items:
                bad = 0
                for a in range(ring.order):
                    restricted = field_matmul(field, ring.expanded_column_generator(a), item["basis"].T)
                    bad += int(field_rank(field, restricted) < c)
                    tests += 1
                probability = Fraction(bad, ring.order)
                failures_all += bad
                all_generator_failures += int(bad == ring.order)
                if item["residue_injective"]:
                    assert probability <= Fraction(c, field.order)
                    good_count += 1
                    failures_good += bad
                    maximum_good = max(maximum_good, probability)
                    schwartz_bounds += 1
                    # The same base-field witness remains nonzero in K.
                    a0, a1 = base_ring.digits[item["minor_witness"]]
                    a = ring.encode((a0, a1))
                    restricted = field_matmul(field, ring.expanded_column_generator(a), item["basis"].T)
                    assert field_rank(field, restricted) == c
            joint_failure = Fraction(failures_all, len(items) * ring.order)
            total_bound = rho_exact(c, spec) + Fraction(c, field.order)
            assert joint_failure <= min(Fraction(1), total_bound)
            records.append({
                "extension_degree": m, "Q": field.order, "dimension": c,
                "subspaces": len(items), "generator_entries": ring.order,
                "restriction_rank_checks": len(items) * ring.order,
                "good_subspaces": good_count,
                "maximum_failure_on_good_subspace": str(maximum_good),
                "schwartz_zippel_bound": str(Fraction(c, field.order)),
                "joint_failure_probability": str(joint_failure),
                "rho_plus_schwartz_bound": str(total_bound),
                "subspaces_failing_for_every_generator": all_generator_failures,
                "good_failure_total": failures_good,
            })
    return {"base_specialization_rank_checks": base_tests,
            "nonzero_minor_witnesses": witnesses,
            "extension_restriction_rank_checks": tests,
            "schwartz_zippel_bounds_checked": schwartz_bounds,
            "records": records}


def collision_checks(spec, field):
    ring = QuadraticRing(field, *spec["coefficients"])
    assert field.order == 4
    generated_ideals = [frozenset(ring.mul(a, b) for b in range(ring.order))
                       for a in range(ring.order)]
    ideals = sorted(set(generated_ideals), key=lambda J: (len(J), tuple(sorted(J))))
    proper = [J for J in ideals if len(J) < ring.order]
    for J in ideals:
        assert 0 in J
        for a in J:
            for b in J:
                assert ring.add(a, b) in J
            for b in range(ring.order):
                assert ring.mul(a, b) in J
    sigma = sum(len(J) for J in proper)  # t = 1, so |J|^t = |J|.
    probability = {}
    pointwise_evaluations = 0
    for x, y in itertools.product(range(ring.order), repeat=2):
        J = generated_ideals[x]
        hits = 0
        for a in range(ring.order):
            hits += int(ring.mul(a, x) == y)
            pointwise_evaluations += 1
        actual = Fraction(hits, ring.order)
        expected = Fraction(1, len(J)) if y in J else Fraction(0)
        assert actual == expected
        probability[(x, y)] = actual
    spheres = defaultdict(list)
    for x, y in itertools.product(range(ring.order), repeat=2):
        coefficients = np.concatenate((ring.digits[x], ring.digits[y]))
        weight = rank_mod(field.digits[coefficients].T, 2)
        spheres[weight].append((x, y))
    assert {r: len(E) for r, E in spheres.items()} == {0: 1, 1: 45, 2: 210}
    sphere_records = []
    source_hash_evaluations, source_pairs, ideal_bounds = 0, 0, 0
    for r, E in sorted(spheres.items()):
        N, M = len(E), ring.order
        collision_numerator, tv_numerator = 0, 0
        for a in range(ring.order):
            counts = Counter(ring.sub(y, ring.mul(a, x)) for x, y in E)
            source_hash_evaluations += N
            collision_numerator += sum(count ** 2 for count in counts.values())
            tv_numerator += sum(abs(M * counts.get(z, 0) - N) for z in range(M))
        collision = Fraction(collision_numerator, ring.order * N * N)
        tv = Fraction(tv_numerator, 2 * ring.order * M * N)
        differences = Counter((ring.sub(x, xp), ring.sub(y, yp))
                              for x, y in E for xp, yp in E)
        source_pairs += N * N
        collision_by_differences = sum((Fraction(count, N * N) * probability[delta]
                                       for delta, count in differences.items()), Fraction(0))
        assert collision == collision_by_differences
        stratum_records = []
        for J in proper:
            difference_mass = Fraction(sum(count for (x, y), count in differences.items()
                                           if x in J and y in J), N * N)
            difference_bound = Fraction(len(J) ** 2, N)
            assert difference_mass <= difference_bound
            ideal_bounds += 1
            stratum_records.append({"ideal_size": len(J),
                                    "difference_in_ideal_probability": str(difference_mass),
                                    "uniform_source_bound": str(difference_bound)})
        collision_bound = Fraction(1, M) + Fraction(sigma, N)
        tv_squared_from_collision = (M * collision - 1) / 4
        tv_squared_bound = Fraction(M * sigma, 4 * N)
        assert collision <= collision_bound
        assert tv * tv <= tv_squared_from_collision <= tv_squared_bound
        sphere_records.append({
            "rank": r, "sphere_size": N, "source_pairs": N * N,
            "actual_average_collision": str(collision),
            "collision_bound": str(collision_bound),
            "actual_joint_total_variation": str(tv),
            "tv_squared_from_actual_collision_bound": str(tv_squared_from_collision),
            "ideal_stratified_tv_squared_bound": str(tv_squared_bound),
            "proper_ideal_strata": stratum_records,
        })
    return {"K_order": field.order, "ring_order": ring.order,
            "ring_blocks": 2, "module_rank": 1, "coefficient_length": 4,
            "ideals": [sorted(J) for J in ideals], "proper_ideal_sizes": [len(J) for J in proper],
            "sum_proper_ideal_sizes": sigma,
            "pointwise_collision_identities": ring.order ** 2,
            "pointwise_generator_evaluations": pointwise_evaluations,
            "source_hash_evaluations": source_hash_evaluations,
            "source_pairs_enumerated": source_pairs,
            "ideal_source_mass_bounds_checked": ideal_bounds,
            "spheres": sphere_records}


def main():
    started = time.perf_counter()
    fields = {m: Field(2, m) for m in (1, 2, 3)}
    report = {
        "status": "passed", "audit_reference_date": "2026-12-17",
        "scope": "Exhaustive component checks only; not the full search-to-decision reduction.",
        "parameter_note": "q=2,d=2,s=2,t=1. K=F4/F8 for restrictions; K=F4 for source hashing. No m>=n requirement is used for these component lemmas.",
        "field_moduli": {str(m): field.modulus for m, field in fields.items()},
        "moduli": [],
    }
    for spec in MODULI:
        product = 1
        for factor, multiplicity in zip(spec["distinct_factors_binary"], spec["multiplicities"]):
            for _ in range(multiplicity):
                product = polynomial_product_binary(product, factor)
        f0, f1 = spec["coefficients"]
        assert product == 4 + 2 * f1 + f0
        details, structural = structural_subspaces(spec)
        pairing = [frobenius_pairing_check(QuadraticRing(fields[m], f0, f1)) for m in (1, 2, 3)]
        restrictions = restriction_checks(spec, details, fields)
        collisions = collision_checks(spec, fields[2])
        report["moduli"].append({
            "name": spec["name"], "kind_over_F2": spec["kind_over_F2"],
            "distinct_factor_degrees_over_F2": [f.bit_length() - 1 for f in spec["distinct_factors_binary"]],
            "multiplicities": spec["multiplicities"],
            "structural_probabilities": structural, "frobenius_pairing": pairing,
            "restrictions": restrictions, "hash_collisions": collisions,
        })
    mods = report["moduli"]
    report["totals"] = {
        "distinct_base_subspaces_per_modulus": 51,
        "modulus_subspace_cases": 153,
        "rho_probability_cases": 9,
        "base_specialization_rank_checks": sum(x["restrictions"]["base_specialization_rank_checks"] for x in mods),
        "nonzero_minor_witnesses": sum(x["restrictions"]["nonzero_minor_witnesses"] for x in mods),
        "extension_restriction_rank_checks": sum(x["restrictions"]["extension_restriction_rank_checks"] for x in mods),
        "schwartz_zippel_bounds_checked": sum(x["restrictions"]["schwartz_zippel_bounds_checked"] for x in mods),
        "bilinear_pairing_checks": sum(y["bilinear_pairing_checks"] for x in mods for y in x["frobenius_pairing"]),
        "multiplication_adjoint_checks": sum(y["multiplication_adjoint_checks"] for x in mods for y in x["frobenius_pairing"]),
        "row_column_orientation_checks": sum(y["row_column_orientation_checks"] for x in mods for y in x["frobenius_pairing"]),
        "pointwise_collision_identities": sum(x["hash_collisions"]["pointwise_collision_identities"] for x in mods),
        "pointwise_generator_evaluations": sum(x["hash_collisions"]["pointwise_generator_evaluations"] for x in mods),
        "source_hash_evaluations": sum(x["hash_collisions"]["source_hash_evaluations"] for x in mods),
        "source_pairs_enumerated": sum(x["hash_collisions"]["source_pairs_enumerated"] for x in mods),
        "ideal_source_mass_bounds_checked": sum(x["hash_collisions"]["ideal_source_mass_bounds_checked"] for x in mods),
        "exact_rank_sphere_cases": 9,
    }
    report["elapsed_seconds"] = round(time.perf_counter() - started, 6)
    target = HERE / "verify_module_geometry.json"
    target.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": report["status"], "report": str(target),
                      "totals": report["totals"], "elapsed_seconds": report["elapsed_seconds"]}, indent=2))


if __name__ == "__main__":
    main()


