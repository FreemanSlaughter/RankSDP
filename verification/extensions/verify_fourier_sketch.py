#!/usr/bin/env python3
"""Finite stochastic Fourier-sketch checks, not a complete RSD decoder."""
import itertools
import json
import math
from pathlib import Path
import numpy as np


def vectors(p, d):
    return np.array(list(itertools.product(range(p), repeat=d)), dtype=np.int64)


def indices(xs, p):
    return xs @ (p ** np.arange(xs.shape[1]-1, -1, -1, dtype=np.int64))


def moments():
    rng = np.random.default_rng(170126)
    count, ratio = 0, 0.0
    for p in (2, 3):
        xs, zs = vectors(p, 2), vectors(p, 2)[1:]
        matrices = vectors(p, 4).reshape(-1, 2, 2)
        omega = np.exp(2j*np.pi/p)
        shifts = np.array([[0, 0], [1, 0], [0, 1]])
        profiles = [np.array(v, float) for v in itertools.product((0, 1), repeat=4)] if p == 2 else [rng.uniform(size=9) for _ in range(16)]
        for f in profiles:
            for target in xs:
                coeff = np.mean(f * omega ** (-(xs @ target) % p))
                for shift in shifts:
                    values, noise = [], []
                    for matrix in matrices:
                        points = zs @ matrix.T % p
                        vals = f[indices((points+shift) % p, p)]
                        values.append(np.mean(vals * omega ** (-(points @ target) % p)))
                        noise.append(np.sum(vals*(1-vals)) / len(zs)**2)
                    expected = omega ** (int(shift @ target) % p) * coeff
                    assert abs(np.mean(values)-expected) < 2e-12
                    var = float(np.mean(np.abs(np.array(values)-expected)**2)+np.mean(noise))
                    bound = (p-1)/len(zs)
                    assert var <= bound+2e-12
                    ratio = max(ratio, var/bound)
                    count += 1
    return {"cases": count, "largest_variance_to_bound_ratio": ratio}


def listing(p, dimension, tau, seed):
    rng = np.random.default_rng(seed)
    sep = 2*math.sin(math.pi/p)
    eta = sep*tau/16
    required = 4*(dimension+1)*(p-1)/eta**2
    t = 1
    while p**t-1 < required:
        t += 1
    size = p**t
    z = vectors(p, t)
    matrix = rng.integers(0, p, size=(dimension, t), dtype=np.int64)
    points = z @ matrix.T % p
    target = np.arange(1, dimension+1, dtype=int) % p
    shifts = np.vstack((np.zeros((1, dimension), dtype=int), np.eye(dimension, dtype=int)))
    scores = []
    amplitude, offset = (0.35, 0.0) if p == 2 else (0.45, 0.37)
    for shift in shifts:
        vals = 0.5+amplitude*np.cos(2*np.pi*((points+shift) % p @ target)/p+offset)
        sampled = (rng.random(size) < vals).astype(float)
        sampled[0] = 0
        scores.append(np.fft.fftn(sampled.reshape((p,)*t)).reshape(-1)/(size-1))
    scores = np.array(scores)
    mass = float(np.sum(np.abs(scores[0])**2))
    assert mass <= size/(size-1)+1e-12
    labels = np.flatnonzero(np.abs(scores[0]) >= tau/2)
    assert len(labels) <= 8/tau**2
    omega = np.exp(2j*np.pi/p)
    decoded = np.zeros((len(labels), dimension), dtype=int)
    for j in range(dimension):
        distances = np.abs(scores[j+1, labels, None]-scores[0, labels, None]*omega**np.arange(p))
        decoded[:, j] = np.argmin(distances, axis=1)
    target_index = int(indices((matrix.T @ target % p)[None, :], p)[0])
    assert target_index in labels
    assert np.any(np.all(decoded == target, axis=1))
    return {"prime": p, "dimension": dimension, "threshold": tau, "sketch_size": size,
            "profile_queries": (dimension+1)*(size-1), "retained_labels": len(labels),
            "candidate_bound": math.ceil(8/tau**2), "target_recovered": True,
            "parseval_mass": mass}


def main():
    report = {"scope": "Finite proof-component checks using floating-point arithmetic, not exact symbolic Fourier computation, a full RSD reduction, or formal proof verification.",
              "exhaustive_moments_numerical": moments(), "stochastic_examples": []}
    for p, d, tau in ((2, 4, 0.3), (3, 3, 0.2)):
        for seed in range(5):
            report["stochastic_examples"].append(listing(p, d, tau, 17700+seed))
    report["all_checks_passed"] = True
    Path(__file__).with_suffix('.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
