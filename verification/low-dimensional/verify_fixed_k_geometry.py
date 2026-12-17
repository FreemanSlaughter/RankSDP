#!/usr/bin/env python3
"""Bounded component checks for the fixed-k proof.

This is a finite mathematical audit, not an implementation of the reduction.
It checks GL_3-invariant projection identities, hidden-label laws, and three
extension-field equations in deliberately tiny examples.
"""

from __future__ import annotations

import itertools
import json
import math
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


def rank_three_projection(q, n):
    k = 3
    vv = vectors(q, n)
    size = len(vv)
    indices = np.asarray(list(itertools.product(range(size), repeat=k)), dtype=np.int64)
    rows = vv[indices]
    keys = [row_key(row, q) for row in rows]
    rng = np.random.default_rng(20261217 + q * 10 + n)
    scores = {key: float(rng.random()) for key in sorted(set(keys))}
    values = np.asarray([scores[key] for key in keys])
    f = values.reshape((size,) * k)
    fhat = (np.fft.fftn(values.reshape((q,) * (k * n))) / len(values)).reshape(f.shape)
    independent = np.asarray([len(key) == k for key in keys])
    generators = []
    for i in range(k):
        for j in range(k):
            if i != j:
                g = np.eye(k, dtype=np.int64)
                g[i, j] = 1
                generators.append(g)
    for i in range(k - 1):
        g = np.eye(k, dtype=np.int64)
        g[[i, i + 1]] = g[[i + 1, i]]
        generators.append(g)
    if q > 2:
        g = np.eye(k, dtype=np.int64)
        g[0, 0] = 2
        generators.append(g)
    powers = q ** np.arange(n - 1, -1, -1)
    invariance_error = 0.0
    for g in generators:
        transformed = np.einsum("ab,nbc->nac", g, rows) % q
        transformed_indices = transformed @ powers
        flat = transformed_indices @ (size ** np.arange(k - 1, -1, -1))
        invariance_error = max(invariance_error, float(np.max(np.abs(values - values[flat]))))
    assert invariance_error == 0.0
    coefficients = [(-1) ** t * q ** (t * (t - 1) // 2) * gaussian(q, k, t)
                    for t in range(k + 1)]
    profiles = []
    for u_dim in range(n + 1):
        in_u = np.all(vv[:, u_dim:] == 0, axis=1)
        in_l = np.all(vv[:, :u_dim] == 0, axis=1)
        u_indices = np.flatnonzero(in_u)
        expected = 0.0
        for t, coefficient in enumerate(coefficients):
            axes = [u_indices if i < k - t else np.arange(size) for i in range(k)]
            expected += coefficient * float(f[np.ix_(*axes)].mean())
        selected = independent & np.all(in_l[indices], axis=1)
        actual = fhat.reshape(-1)[selected].sum()
        ell = n - u_dim
        count = math.prod(q ** ell - q ** i for i in range(k)) if ell >= k else 0
        assert int(selected.sum()) == count
        error = float(abs(actual - expected))
        assert error < 2e-11
        profiles.append({"label_dimension": u_dim, "frequency_count": count,
                         "projection_error": error})
    return {"q": q, "n": n, "k": k, "function_domain_size": len(values),
            "distinct_row_spaces": len(scores), "gl_generators_checked": len(generators),
            "invariance_error": invariance_error, "profiles": profiles}


def exact_quotient_chain():
    output = []
    for q, ell, steps in ((2, 4, 3), (2, 5, 2), (3, 4, 2), (3, 3, 3)):
        counts = Counter()
        for entries in itertools.product(range(q), repeat=ell * steps):
            matrix = np.asarray(entries).reshape(steps, ell)
            counts[ell - rank_mod(matrix, q)] += 1
        total = q ** (ell * steps)
        exact = {d: Fraction(c, total) for d, c in counts.items()}
        chain = {ell: Fraction(1)}
        for _ in range(steps):
            nxt = defaultdict(Fraction)
            for d, mass in chain.items():
                stay = Fraction(1, q ** d)
                nxt[d] += mass * stay
                if d:
                    nxt[d - 1] += mass * (1 - stay)
            chain = dict(nxt)
        assert exact == chain
        tail = sum((p for d, p in exact.items() if d >= 4), Fraction(0))
        bound = Fraction(gaussian(q, ell, 4), q ** (4 * steps)) if ell >= 4 else Fraction(0)
        assert tail <= bound
        output.append({"q": q, "ell": ell, "steps": steps, "matrices_enumerated": total,
                       "exact_codimension_distribution": {str(d): str(p) for d, p in sorted(exact.items())},
                       "rank_three_endpoint_tail": str(tail), "union_bound": str(bound)})
    return output


def uniform_hidden_labels():
    output = []
    for q, n, r, steps in ((2, 4, 1, 2), (3, 3, 1, 2), (2, 4, 2, 1)):
        initial = list(subspaces(q, n, r))
        assert len(initial) == gaussian(q, n, r)
        vv = vectors(q, n)
        counts = Counter()
        for v in initial:
            for row_indices in itertools.product(range(len(vv)), repeat=steps):
                key = row_key(np.vstack([v, vv[list(row_indices)]]), q)
                counts[key] += 1
        by_dim = defaultdict(list)
        for key, count in counts.items():
            by_dim[len(key)].append(count)
        details = []
        for d, values in sorted(by_dim.items()):
            assert len(values) == gaussian(q, n, d)
            assert min(values) == max(values)
            details.append({"dimension": d, "subspaces": len(values), "count_each": values[0]})
        output.append({"q": q, "n": n, "initial_dimension": r, "steps": steps,
                       "labeled_paths": sum(counts.values()), "conditional_uniformity": details})
    return output


def ideal_stationarity():
    output = []
    for q, m, n, r in ((2, 3, 3, 1), (2, 3, 3, 2), (3, 3, 3, 1)):
        basis = np.eye(n, dtype=np.int64)[:r]
        errors = vectors(q, m * r).reshape(-1, m, r) @ basis % q
        amplitudes = vectors(q, m)
        total_per_row = len(errors) * len(amplitudes)
        checked = 0
        support_sizes = set()
        for v in vectors(q, n):
            label = row_key(np.vstack([basis, v]), q)
            dim = len(label)
            transformed = (errors[:, None] + amplitudes[None, :, :, None] * v[None, None, None, :]) % q
            counter = Counter(tuple(map(int, row)) for row in transformed.reshape(-1, m * n))
            assert len(counter) == q ** (m * dim)
            expected_count = total_per_row // len(counter)
            assert set(counter.values()) == {expected_count}
            for key in counter:
                matrix = np.asarray(key).reshape(m, n)
                assert row_key(np.vstack([np.asarray(label), matrix]), q) == label
            support_sizes.add(len(counter))
            checked += total_per_row
        full_columns = math.prod(q ** m - q ** i for i in range(r))
        exact_tv = 1 - Fraction(full_columns, q ** (m * r))
        formula_tv = 1 - math.prod(1 - Fraction(q ** i, q ** m) for i in range(r))
        assert exact_tv == formula_tv
        output.append({"q": q, "m": m, "n": n, "r": r,
                       "coefficient_masks_enumerated": checked,
                       "conditional_uniform_support_sizes": sorted(support_sizes),
                       "initial_source_tv_exact": str(exact_tv)})
    return output


def field_matmul(field, a, b):
    a, b = np.asarray(a), np.asarray(b)
    result = np.zeros((a.shape[0], b.shape[1]), dtype=np.int64)
    for i in range(a.shape[0]):
        for j in range(b.shape[1]):
            result[i, j] = field.dot(a[i], b[:, j])
    return result


def field_rank(field, matrix):
    a = np.asarray(matrix).copy()
    row = 0
    for col in range(a.shape[1]):
        pivot = next((i for i in range(row, a.shape[0]) if a[i, col]), None)
        if pivot is None:
            continue
        a[[row, pivot]] = a[[pivot, row]]
        a[row] = field.mul(a[row], field.inv_table[a[row, col]])
        for i in range(a.shape[0]):
            if i != row:
                a[i] = field.sub(a[i], field.mul(a[i, col], a[row]))
        row += 1
        if row == a.shape[0]:
            break
    return row


def solve_row_system(field, matrix, rhs):
    k = len(rhs)
    augmented = np.column_stack([np.asarray(matrix).T, rhs]).copy()
    for col in range(k):
        pivot = next(i for i in range(col, k) if augmented[i, col])
        augmented[[col, pivot]] = augmented[[pivot, col]]
        augmented[col] = field.mul(augmented[col], field.inv_table[augmented[col, col]])
        for i in range(k):
            if i != col:
                augmented[i] = field.sub(augmented[i], field.mul(augmented[i, col], augmented[col]))
    return augmented[:, k]


def base_nullspace(rows, q, n):
    reduced = row_key(rows, q)
    pivots = [next(j for j, value in enumerate(row) if value) for row in reduced]
    free = [j for j in range(n) if j not in pivots]
    result = np.zeros((len(free), n), dtype=np.int64)
    for t, j in enumerate(free):
        result[t, j] = 1
        for i, pivot in enumerate(pivots):
            result[t, pivot] = -reduced[i][j] % q
    return result


def three_equation_recovery():
    q, m, n, k = 2, 5, 5, 3
    field = Field(q, m)
    evaluations = np.asarray([q ** j for j in range(n)])
    generator = np.zeros((k, n), dtype=np.int64)
    generator[0] = evaluations
    for i in range(1, k):
        generator[i] = field.mul(generator[i - 1], generator[i - 1])
    assert field_rank(field, generator) == k
    restrictions = list(subspaces(q, n, k))
    assert len(restrictions) == gaussian(q, n, k)
    for b_rows in restrictions:
        assert field_rank(field, field_matmul(field, generator, b_rows.T)) == k
    rng = np.random.default_rng(3172026)
    choices = {d: list(subspaces(q, d, k)) for d in (3, 4)}
    trials, rank_drops = 128, 0
    for trial in range(trials):
        message = rng.integers(field.order, size=k)
        v = rng.integers(q, size=n)
        while not np.any(v):
            v = rng.integers(q, size=n)
        amplitude = int(rng.integers(1, field.order))
        error = field.mul(amplitude, v)
        codeword = field_matmul(field, message[None, :], generator)[0]
        y = field.add(codeword, error)
        if trial % 2 == 0:
            mask_row, mask_amplitude = v.copy(), amplitude
        else:
            mask_row = rng.integers(q, size=n)
            while rank_mod(np.stack([v, mask_row]), q) < 2:
                mask_row = rng.integers(q, size=n)
            mask_amplitude = int(rng.integers(field.order))
        prefix_error = field.add(error, field.mul(mask_amplitude, mask_row))
        prefix_y = field.add(codeword, prefix_error)
        kernel = base_nullspace(np.stack([v, mask_row]), q, n)
        d = len(kernel)
        choice = choices[d][int(rng.integers(len(choices[d])))]
        b_rows = choice @ kernel % q
        b = b_rows.T
        assert rank_mod(b_rows, q) == k
        assert np.all(field_matmul(field, error[None, :], b) == 0)
        projected_generator = field_matmul(field, generator, b)
        rhs = field_matmul(field, y[None, :], b)[0]
        prefix_rhs = field_matmul(field, prefix_y[None, :], b)[0]
        assert np.array_equal(rhs, prefix_rhs)
        recovered = solve_row_system(field, projected_generator, rhs)
        assert np.array_equal(recovered, message)
        assert rank_mod(field.digits[error].T, q) == 1
        if rank_mod(field.digits[prefix_error].T, q) == 0:
            rank_drops += 1
    assert rank_drops >= trials // 2
    return {"q": q, "m": m, "n": n, "k": k, "field_size": field.order,
            "field_modulus_low_to_high": field.modulus,
            "all_k_subspace_restrictions_checked": len(restrictions),
            "recovery_trials": trials, "successful_recoveries": trials,
            "prefix_rank_drop_cases": rank_drops}


def main():
    results = {
        "scope": "Finite proof-component checks only. No full search-to-decision reduction is implemented.",
        "rank_three_projection": [rank_three_projection(q, n) for q, n in ((2, 3), (2, 4), (3, 3))],
        "exact_quotient_chain": exact_quotient_chain(),
        "uniform_hidden_labels": uniform_hidden_labels(),
        "ideal_stationarity": ideal_stationarity(),
        "three_equation_recovery": three_equation_recovery(),
        "all_checks_passed": True,
    }
    destination = HERE / "verify_fixed_k_geometry.json"
    destination.write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps({"all_checks_passed": True, "output": str(destination),
                      "projection_cases": len(results["rank_three_projection"]),
                      "recovery_trials": results["three_equation_recovery"]["recovery_trials"]}))


if __name__ == "__main__":
    main()
