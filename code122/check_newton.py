#!/usr/bin/env python3
"""Independent finite tests for the two polygon criteria in Sections 9 to 11.

Run as a standalone program with NumPy and SymPy. All matrix arithmetic
in the tests is integral. No output file from the submission is read.
"""

from collections import Counter
from itertools import combinations, permutations, product
from math import comb
from random import Random

import numpy as np
import sympy as sp


def check(ok, claim):
    if not ok:
        raise ArithmeticError(claim)


def points(p, f):
    return np.array(list(product(range(p), repeat=f)), dtype=np.int64)


def rank(matrix, p):
    """Eliminate rows modulo the prime p."""
    work = matrix.copy() % p
    r = 0
    for j in range(work.shape[1]):
        pivots = np.flatnonzero(work[r:, j])
        if not len(pivots):
            continue
        i = r + int(pivots[0])
        work[[r, i]] = work[[i, r]]
        scale = pow(int(work[r, j]), -1, p)
        factors = (work[r+1:, j]*scale) % p
        work[r+1:] = (work[r+1:] - np.outer(factors, work[r])) % p
        r += 1
    return r


def binary_eight():
    """Exhaust all normalized phases and all permutations fixing zero."""
    v = points(2, 3)
    phases = np.column_stack((np.zeros(128, dtype=np.int64), points(2, 7)))
    T = phases.sum(axis=1) % 2
    walsh = 1 - 2*((v @ v.T) % 2)
    counts = Counter()
    ranks = Counter()
    seen_rank_two = 0
    for perm in permutations(range(1, 8)):
        sigma = [0, *perm]
        B = (v[sigma].T @ v) % 2
        k_rank = rank(B, 2)
        ranks[k_rank] += 1
        delta = int(k_rank == 3)
        s2 = sum(B[i,i]*B[j,j]-B[i,j]*B[j,i] for i,j in combinations(range(3),2)) % 2
        seen_rank_two += int(k_rank == 2 and s2 == 1)
        H = walsh[:, sigma][None, :, :] * (1 - 2*phases[:, None, :])
        power = H
        traces = [np.zeros(len(phases), dtype=np.int64)]
        e = [traces[0] + 1]
        for k in range(1, 5):
            traces.append(np.trace(power, axis1=-1, axis2=-2))
            total = sum((-1)**(j-1)*traces[j]*e[k-j] for j in range(1, k+1))
            check(not (total % k).any(), "Nonintegral Newton coefficient")
            e.append(total // k)
            check(not (e[k] % (1 << k)).any(), "Lower bound at q = 8")
            if k < 4:
                power = power @ H

        # P1 has its middle vertex at 4. For P2 the middle slopes
        # are 3/2, so the integer middle height must be at least 5.
        p1 = e[4] % 32 != 0
        p2 = (~p1) & (e[3] % 16 != 0)
        check(np.all(p1 == (T*delta)), "P1 test at q = 8")
        check(np.all(p2[T == 0] == delta), "P2 on T = 0 at q = 8")
        check(np.all((e[3] // 8) % 2 == (delta + T*s2) % 2), "Third residue at q = 8")
        if not delta:
            # At q = 8, check the linear test in Section 11 on every input
            # by reconstructing the residue from its values on unit vectors.
            linear = (e[3] // 8) % 2
            weights = linear[[64, 32, 16, 8, 4, 2, 1]]
            check(linear[0] == 0 and np.all(linear == (phases[:, 1:] @ weights) % 2),
                  "Linearity of the residue at q = 8")
        for t in (0, 1):
            counts["P1", t] += int(np.sum(p1 & (T == t)))
            counts["P2", t] += int(np.sum(p2 & (T == t)))
    check([ranks[i] for i in range(4)] == [168,1176,2352,1344], "Rank histogram at q = 8")
    check(seen_rank_two == 1344, "Rank two with nonzero second coefficient")
    check([counts[k,t] for k in ("P1","P2") for t in (0,1)] == [0,86016,86016,86016],
          "Exact order eight counts")
    print("q = 8, all 645120 cases with sigma(0) = tau(0) = 0")
    for t in (0, 1):
        print(f"  T = {t}, P1 = {counts['P1', t]}, P2 = {counts['P2', t]}")


def field_product(a, b):
    """Multiplication over the binary field modulo X^5 + X^2 + 1."""
    value = 0
    for _ in range(5):
        if b & 1:
            value ^= a
        b >>= 1
        a <<= 1
        if a >= 32:
            a ^= 37
    return value


def field_trace(a):
    value = 0
    for _ in range(5):
        value ^= a
        a = field_product(a, a)
    return value


def valuation(x, p):
    if not x:
        return float("inf")
    level = 0
    while x % p == 0:
        x //= p
        level += 1
    return level


def test_vertices(vals, f, K, heights):
    """Read polygon contacts from the actual characteristic coefficients."""
    mid = len(vals) - 1
    check(all(vals[k] >= heights[k]+1 for k in range(1, mid+1)), "Global bound")
    p1 = all(vals[k] == heights[k]+1 for k in K[1:])
    above = all(vals[k] >= heights[k]+2 for k in range(K[1], mid+1))
    p2 = above and vals[f] == f and all(vals[k] == heights[k]+2 for k in K[2:])
    return p1, p2, above


def binary_thirty_two(rng):
    """Check inversion and every swap prescribed by the inversion corollary."""
    inv = [0] + [next(x for x in range(1, 32) if field_product(x, y) == 1)
                 for y in range(1, 32)]
    v = points(2, 5)
    columns = [v[:, i] for i in range(5)]
    columns.extend(v[:, i]*v[:, j] for i, j in combinations(range(5), 2))
    U = np.column_stack(columns)
    walsh = 1 - 2*((v @ v.T) % 2)
    heights = np.cumsum([0] + sorted(v.sum(axis=1)))
    counts = Counter()
    swaps = [i for i in range(2, 32) if field_trace(i ^ inv[i]) == 0]
    for z in [1] + swaps:
        sigma = inv[:]
        sigma[1], sigma[z] = sigma[z], sigma[1]
        W = U[sigma]
        B = (W.T @ U) % 2
        check(rank(B[:5, :5], 2) == 5, "Degree-one rank at q = 32")
        check(rank(B, 2) == (15 if z == 1 else 14), "Degree-two rank at q = 32")
        joined = np.column_stack((np.ones(32, dtype=np.int64), U, W))
        check(rank(joined, 2) == (31 if z == 1 else 30), "Intersection dimension")
        for trial in range(12):
            tau = np.array([0] + [rng.randrange(2) for _ in range(30)] + [0])
            T = trial % 2
            tau[-1] = (tau.sum() + T) % 2
            H = walsh[:, sigma]*(1 - 2*tau)
            poly = sp.Matrix(H.tolist()).charpoly().all_coeffs()
            vals = [valuation(int(e), 2) for e in poly[:17]]
            p1, p2, above = test_vertices(vals, 5, [1, 6, 16], heights)
            check(p1 == bool(T and z == 1), "P1 at q = 32")
            if T == 0:
                border = np.block([[np.array([[tau.sum() // 2]]), (tau @ U)[None, :]],
                                   [(W.T @ tau)[:, None], B]])
                check(above and p2 == (rank(border, 2) == 16), "P2 at q = 32")
            counts[z == 1, "P1" if p1 else "P2" if p2 else "other"] += 1
    print(f"q = 32, inversion and {len(swaps)} swaps, 12 sampled phases each")
    for plain, label in [(True, "inversion"), (False, "swaps")]:
        values = [counts[plain, key] for key in ("P1", "P2", "other")]
        print(f"  {label}, P1 = {values[0]}, P2 = {values[1]}, other = {values[2]}")


def cyclotomic_heights(exponents, p):
    """Use traces in the integral group ring, then expand in zeta - 1."""
    q = len(exponents)
    # The array for H^k counts walks by exponent. All counts, including
    # their diagonal sums, are bounded by q^k. For larger orders change
    # the array dtype. Newton's identities below use Python integers.
    check(q**(q//2) < 2**63, "Walk count too large for int64")
    base = (np.arange(p)[:, None, None] == exponents[None, :, :]).astype(np.int64)
    power = base.copy()
    es = [[1] + [0]*(p-1)]
    traces = [None]
    vals = [0]
    for k in range(1, q//2+1):
        traces.append(list(map(int, np.trace(power, axis1=-1, axis2=-2))))
        entries = [sum((-1)**(i-1)*traces[i][j]*es[k-i][(a-j) % p]
                       for i in range(1, k+1) for j in range(p)) for a in range(p)]
        check(all(x % k == 0 for x in entries), "Newton identity in the group ring")
        e = [a // k for a in entries]
        es.append(e)
        # Subtract e[-1] times the cyclotomic polynomial before expanding.
        # All remaining degrees have distinct residues modulo p-1.
        shifted = [sum(comb(j, i)*(e[j] - e[-1]) for j in range(i, p-1))
                   for i in range(p-1)]
        vals.append(min(i + (p-1)*valuation(x, p) for i, x in enumerate(shifted)))
        if k < q//2:
            power = np.array([sum(power[j] @ base[(a-j) % p] for j in range(p))
                              for a in range(p)])
    return vals


def odd_field(p, f, trials, rng):
    v = points(p, f)
    q = len(v)
    R = (f*(p-1) - 1) // 2
    multi = sorted(v, key=sum)
    h = np.cumsum([0] + [sum(e) for e in multi])
    U = np.column_stack([np.prod(v**e, axis=1) for e in multi if 1 <= sum(e) <= R]) % p
    K = [sum(int(sum(e) <= r) for e in multi) for r in range(R+1)]
    counts = Counter()
    for trial in range(trials):
        sigma = rng.sample(range(q), q)
        tau = np.array([0] + [rng.randrange(p) for _ in range(q-1)])
        T = trial % p
        tau[1] = (tau[1] - tau.sum() + T) % p
        vals = cyclotomic_heights((v @ v[sigma].T + tau) % p, p)
        W = U[sigma]
        B = (W.T @ U) % p
        p1, p2, above = test_vertices(vals, f, K, h)
        pred = bool(T and all(rank(B[:k-1, :k-1], p) == k-1 for k in K[1:]))
        check(p1 == pred, "Odd-field P1 test")
        if not T:
            corner = int(tau @ tau)*pow(2, -1, p)
            border = np.block([[np.array([[corner]]), (tau @ U)[None, :]],
                               [(W.T @ tau)[:, None], B]])
            pred = rank(B[:f, :f], p) == f and all(
                rank(border[:k, :k], p) == k for k in K[2:])
            check(above and p2 == pred, "Odd-field P2 test on the phase hyperplane")
        counts["P1" if p1 else "P2" if p2 else "other"] += 1
    print(f"q = {q}, {trials} samples, P1 = {counts['P1']}, "
          f"P2 = {counts['P2']}, other = {counts['other']}")


if __name__ == "__main__":
    rng = Random(2359)
    binary_eight()
    binary_thirty_two(rng)
    for args in [(3, 2, 180), (3, 3, 150), (5, 2, 150), (11, 1, 160), (13, 1, 160)]:
        odd_field(*args, rng)
    print("All checks passed.")
