"""Rational audit of the released experiment, independent of the Go planner.

Inputs are public schedule choices recorded before timing. Recover split
primes, level sizes, instruction counts and cut displacements from them.
The probability space uses independent uniform cuts and bounded errors.
This file makes no hardness estimate.
"""

import itertools
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from math import ceil, gcd, log2, prod, sqrt

from auxiliary import ETA, factors
from certify import require

N = 65536
split = cache(factors)


def exponent(err):
    """Largest integer e with err <= 2**-e. Do not round a logarithm."""
    require(0 < err < 1, "invalid probability bound")
    return (err.denominator // err.numerator).bit_length() - 1


def permutation_bound(err, n, limbs, cost, outputs):
    """Transfer the uniform-cut bound to ideal CTR without adding a birthday term.

    The two parties consume one *common* stream. Count an entire polynomial
    even when a cut needs just one residue per limb. Every proposed word
    succeeds with probability at least 1/2 under iid coins. Fewer than
    2**40 successes in 2**44 independent blocks has probability < 2**-512,
    even counting just one 64-bit word per block. Condition the iid blocks
    on being distinct. The resulting sequence is exactly ideal CTR.
    This is an ideal-permutation statement, not a concrete AES estimate.
    """
    calls = cost["inner"] + cost["outer"] + 2 * cost["resets"] + outputs
    require(calls * limbs * n < 2**40, "shift allowance")
    return (err + Fraction(1, 2**512)) / (1 - Fraction(1, 2**41))


def log_bound(n, terms):
    d = n.bit_length() - 1
    require(n == 1 << d and d >= 4, "log dimension")

    def reverse(k):
        return 1 + 12 * (k - 1)

    def table(k):
        return 2 * reverse(k) + 14 * k - 3

    require(
        terms == 4 * (table(d - d // 2) + 2 * table(d // 2) + 4 * reverse(d) + 2),
        "logarithmic transform",
    )
    t = prod(split(N, 55, 4))
    p = t * prod(split(N, 59, 60))
    q = prod(split(N, 60, 128))
    h = 9
    v = 64 * n**9 * h**2 * (t // 2) ** 15
    f = n**2 * h * (t // 2) + p * (2 * n + 1) * ETA
    require(gcd(p, q) == 1 and 2 * f < q, "log modulus")
    # Two complete transforms (load, product), two resets and one output.
    return (
        2 * (terms + 2) * (Fraction((n + n * n) * v, p) + Fraction(n * n * v * f, q))
        + Fraction((n + n * n) * (3 + h), t)
        + Fraction(n * h, p)
    )


def tile(diagonals, signs, inputs, outputs, weights):
    """Choose a rectangle by weighted switch count, distance, then width."""

    def candidate(w):
        g = signs * ceil(diagonals / w)
        total = weights[0] * inputs * w + weights[1] * outputs * g
        return total, abs(w - round(sqrt(diagonals * signs))), w, g

    return min(map(candidate, range(1, diagonals + 1)))[2:]


@dataclass
class Budget:
    p: int
    q: int
    t: int
    inner: int = 0
    outer: int = 0
    reset: int = 0

    def mul(self, height, phase):
        require(2 * phase < self.q, "outer phase")
        self.inner += (N + N**2) * height
        self.outer += N**2 * height * phase

    def switch(self, count, height):
        self.mul(count * height, 1 + ETA * self.p)

    def parts(self):
        return (
            Fraction(self.inner, self.p),
            Fraction(self.outer, self.q),
            Fraction(self.reset, self.t),
        )


def group_norm(qprimes, d):
    """Sum of maximum centered digit magnitudes for d disjoint CRT groups."""
    if not d:
        return 0
    require(1 <= d <= len(qprimes), "gadget size")
    cuts = [j * len(qprimes) // d for j in range(d + 1)]
    return sum(prod(qprimes[a:b]) // 2 for a, b in itertools.pairwise(cuts))


def read_profile(cfg):
    require(cfg["n"] == N and cfg["shared"] and cfg["target"] == 180, "experiment profile")
    nf = cfg["branches"]
    if nf == 1:
        ts = [prod(split(N, 55, 4))]
        ps = split(N, 55, 4) + split(N, 59, 11)
    else:
        per = ceil(4 / nf)
        primes = split(N, ceil(220 / (nf * per)), nf * per)
        ts = [prod(primes[j : j + per]) for j in range(0, nf * per, per)]
        ps = split(N, 59, 14) + (split(N, 58, 1) if cfg["p_bits"] == 884 else ())
    qs = split(N, 60, 29)
    p, q, t = prod(ps), prod(qs), prod(ts)
    require(gcd(p * t, q) == 1 and all(gcd(u, t // u) == 1 for u in ts), "CRT moduli")
    for x, y in zip("pqt", [p, q, t], strict=True):
        require(cfg[x + "_bits"] == y.bit_length(), x + " bit length")
    return ps, qs, ts, Budget(p, q, t)


def certify_schedule(cfg):
    """Check the complete transcript, with both output releases on continuation."""
    ps, qs, ts, budget = read_profile(cfg)
    f = len(ts)
    r = 3 if f == 1 else 1
    m = cfg["reverse_digits"]
    first = cfg["first_reverse_digits"]
    product = cfg["op"] == "product"
    private = cfg["op"] == "private"
    direct = cfg["direct"]
    final = cfg["output_only"]
    blocks, ds = cfg["blocks"], cfg["digits"]
    steps = sum(blocks)
    width = cfg["window"]
    require(len(ds) == steps and all((d == 0) == direct for d in ds), "bridge sizes")
    require(not final or len(blocks) == 1, "terminal path")
    require(not private or all(b % 2 == 0 for b in blocks), "private block")
    require(steps == (2 + cfg["again"] if product else (1 + private) * ceil(16 / width)), "program")
    early, last = ((3, 5), (5, 2)) if cfg["weighted"] else ((1, 1), (1, 1))
    b = c = 256
    i, j = tile(b, 1, 1, r, early)
    k, l = tile(c - 1, 2, r, 1, early)
    u, g = tile(c - 1, 2, 1, m, early)
    v, h = tile(b, 1, m, 1, last)
    p, t = budget.p, budget.t
    inputs = units = base = lifts = switches = matrix = prep = 0
    units += 1
    # Number of ciphertext bodies by source key. A public key under the
    # destination occupies a distinct base at the start of its own level.
    bodies = [0]
    spare = 0 if cfg["per_level"] else 2
    offset = 0
    for block, length in enumerate(blocks):
        if block:
            bodies.extend([i, j, k, l, 0])
            switches += i + r * (j + k) + l
            lifts += i + r * (k + 1) + 1
            matrix += r * (b + 2 * (c - 1))
        for step in range(offset, offset + length):
            d = ds[step]
            bodies[-1] += 2 if direct else (3 - cfg["per_level"]) * d
            bodies.append(int(cfg["per_level"] and not direct))
            w = 1 if product else min(width, 16 - width * (step // (1 + private)))
            radix = 1 << w
            inputs += radix - 1 + int(private and step % 2 and step > 1)
            if private:
                units += int(step > 0 and step % 2 == 0)
                if step % 2:
                    products = prepared = radix - (step == 1)
                    outputs = 1
                else:
                    products = radix - 1 if step == 0 else 2 * radix - 1
                    outputs = prepared = radix - (step == 0)
            else:
                units += int(not product) * (1 + int(block > 0 and step == offset and w > 1))
                target = (cfg["threshold"] >> (width * step)) % radix
                products = prepared = 1 + int(step > 0 and 0 < target < radix - 1)
                outputs = 1
            prep += 3 * d * prepared
            base += products
            lifts += 2 * outputs
        if not final:
            a = first if block == 0 else m
            bodies[-1] += u
            bodies.extend([g, v, h, 0])
            switches += u + a * (g + v) + h
            lifts += u + a * (1 + v) + 2
            matrix += 2 * (c - 1) * a + b
        offset += length
    pub = 8 * N * len(qs) * (sum(bodies) + max(bodies) + spare)
    expected = {
        "public_bytes": pub,
        "input_bytes_per_slot": 16 * len(qs) * inputs * f * (1 + direct),
        "units_per_server_B": 16 * N * len(ps) * units,
        "switches": switches * f,
        "prep_scalings": prep * f,
        "base_products": base * f,
        "outer": lifts * f,
        "public_components": 2 * f * matrix,
        "resets": 0 if final else len(blocks),
    }
    for field, value in expected.items():
        if field in cfg:
            require(cfg[field] == value, f"{field} {cfg[field]} != {value}")
    for factor in ts:
        half = factor // 2
        limit = half + 1
        fw = (1 << 73) if r > 1 else half
        require(half <= fw**r, "forward digit range")
        error = (2 * N + 1) * ETA * p
        if direct:
            phase = N * limit * (1 + p * ETA) + error
        else:
            phase = N * (limit + error)
        step = 0
        for ix, length in enumerate(blocks):
            rev = m if ix else first
            digit = half if rev == 1 else 1 << ceil(219 / rev)
            require(half <= digit**rev, "reverse digit range")
            left = 1
            if ix:
                source = 3**step if product else 1
                budget.switch(i, source)
                budget.switch(r * j, i * N * fw * source)
                low = b * N * fw * source
                budget.switch(r * k, low)
                budget.switch(l, r * k * c * half * low)
                left = 2 * c * (c - 1) * r * half * low
            for jx in range(length):
                norm, count = 1, 1
                if private:
                    radix = 1 << min(width, 16 - (step // 2) * width)
                    if step > 0 and step % 2 == 0:
                        left = 2 * left + 1
                    count = radix - (step < 2)
                else:
                    if jx and not product:
                        left += 1
                    if step and not product and min(width, 16 - step * width) > 1:
                        norm = 2
                        left += 1
                bridge = 2 * N * ETA * p * group_norm(qs, ds[step])
                budget.mul(2 * left * count, norm * phase + bridge)
                growth = count if private and step % 2 else norm
                left = limit if step == 0 else N * limit * growth * left
                step += 1
            if final:
                if f > 1:
                    budget.inner += N * left
                continue
            budget.switch(u, left)
            budget.switch(rev * g, c * u * digit * left)
            low = 2 * c * (c - 1) * digit * left
            budget.switch(rev * v, low)
            budget.inner += (N + N**2) * low * rev * v
            row = 2 * c * (c - 1) * half**2 * left * h * v * N
            budget.outer += row * (N + N**2 * (1 + t * ETA))
    out = 9 + 27 * cfg["again"] if product else 1
    if final:
        budget.reset += N * out
    else:
        restored = out + 3 * (blocks[0] == 1) if product else len(blocks)
        budget.reset += (N + N**2) * restored
        budget.inner += N * out
    parts = budget.parts()
    err = sum(parts)
    require(err * 2 ** cfg["target"] < 1, "arithmetic target")
    require(exponent(err) == cfg["certified_bits"], "whole-program exponent")
    require(abs(log2(err) - cfg["approx_log2"]) < 0.000051, "reported probability")
    return parts
