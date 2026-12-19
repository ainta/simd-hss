#!/usr/bin/env python3
"""Checks for the projector and circuit bounds in asymptotics.tex.

Use the trace-dual pairing to construct each full coefficient projector.
Small-factor checks include every nonempty subset of even indices, even
sets that could not encode products because they contain progressions.
"""

from itertools import product
from math import gcd, prod

from certify import FACTORS, require


def trace_basis(p, m, t):
    """Conductor times the dual of X^t, as a signed pair of monomials."""
    h = m // p
    return ((-t, 1), (h - t % h, -1))


def trace(p, m, a):
    if a % (m // p):
        return 0
    return -m // p if a % m else m - m // p


def verify_duals(p, m):
    n = m - m // p
    for t in range(n):
        dual = trace_basis(p, m, t)
        for j in range(n):
            require(
                sum(c * trace(p, m, j + a) for a, c in dual) == m * (j == t), "scaled trace pairing"
            )


def coefficient(p, m, t, g):
    """Weight of g for keeping X^t, reduced modulo the cyclotomic polynomial."""
    h = m // p
    n = m - h
    out = [0] * n
    for a, sign in trace_basis(p, m, t):
        index = (t + a * g) % m
        if index < n:
            out[index] += sign
        else:
            for j in range(index - n, n, h):
                out[j] -= sign
    return out


def counts(p, m, A):
    h = m // p
    n = m - h
    exponents = [2 * a for a in A]
    require(exponents and max(exponents) < n, "guard interval")
    stabilizers = []
    for r in range(h):
        shifted = {1 + t // h for t in exponents if t % h == r}
        if not shifted:
            continue
        require(shifted.isdisjoint({p - u for u in shifted}), "opposite pairs")
        stabilizers.append({c for c in range(1, p) if {c * u % p for u in shifted} == shifted})
    common = set.intersection(*stabilizers)
    require(len(common) * 2 <= p - 1, "stabilizer order")
    covered, support = 0, 0
    for g in range(1, m):
        if gcd(g, m) != 1:
            continue
        values = [
            sum(row) for row in zip(*(coefficient(p, m, t, g) for t in exponents), strict=True)
        ]
        support += int(any(values))
        c = (1 - g) % p
        if not c:
            continue
        covered += int(c not in common)
        require(bool(any(values)) == (c not in common), "support criterion")
        for prime in (2, 3, 5, 7, 11, 13):
            if prime != p:
                require(any(x % prime for x in values) == (c not in common), "residue criterion")
    require(covered == h * (p - 1 - len(common)) and 2 * covered >= n, "support bound")
    return support, covered


def exhaustive(p, m):
    """Evaluate coefficient sums exactly for all supports by Gray-code updates.

    To test a vector for zero, substitute B=4n+1. Since every coordinate
    has absolute value <= n, no nonzero vector can map to zero. We test
    the good residue classes alone to avoid help from g=1 (mod p).
    """
    n = m - m // p
    verify_duals(p, m)
    group = [x for x in range(1, m) if x % p not in (0, 1)]
    base = 4 * n + 1
    terms = []
    for t in range(0, n, 2):
        terms.append(
            [sum(x * base**j for j, x in enumerate(coefficient(p, m, t, g))) for g in group]
        )
    sums = [0] * len(group)
    minimum = n
    for j in range(1, 1 << (n // 2)):
        diff = j & -j
        col = terms[diff.bit_length() - 1]
        if j & (2 * diff):
            sums = [x - y for x, y in zip(sums, col, strict=True)]
        else:
            sums = [x + y for x, y in zip(sums, col, strict=True)]
        minimum = min(minimum, len(group) - sums.count(0))
    require(minimum >= n // 2, "all guarded subsets")
    return (1 << (n // 2)) - 1, minimum


def circuit_check():
    # For the relaxed numerical inequality only, enumerate small dimensions,
    # including odd k and unbalanced lists. All comparisons use integers.
    cases = 0
    for k in range(1, 5):
        d = 2 * k + 1
        for ns in product((2, 4, 6, 12, 18, 20), repeat=k):
            n = prod(ns)
            tmax = n >> k
            for t in {1, max(1, tmax // 3), tmax}:
                a = 0
                # Integer layer sizes maximize the path count when balanced.
                # The real AM-GM relaxation can exceed 2**a when a < d.
                while True:
                    b, r = divmod(a, d)
                    paths = (1 + b) ** (d - r) * (2 + b) ** r
                    if paths >= t:
                        break
                    a += 1
                require(2**a >= paths and (a + d) ** d >= paths * d**d, "path bound")
                require(
                    (n * (1 + a)) ** d >= t**d * (1 << (k * (d - 1))) * n, "depth-normalized bound"
                )
                cases += 1
    return cases


if __name__ == "__main__":
    subsets = 0
    for p, m in [(p, p) for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)] + [
        (3, 9),
        (3, 27),
        (5, 25),
    ]:
        number, minimum = exhaustive(p, m)
        subsets += number
        print(
            f"m={m:2} subsets={number:5} guaranteed classes={minimum:2} limit={(m - m // p) // 2}"
        )
    print("All guarded subsets", subsets)
    for p, m, _, _, A, target in FACTORS:
        verify_duals(p, m)
        s, good = counts(p, m, A)
        require(s == target, "Table 3")
        print(f"Kim m={m} full support={s} certified classes={good} limit={(m - m // p) // 2}")
    print("Integer circuit checks", circuit_check())
