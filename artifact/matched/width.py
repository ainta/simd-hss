#!/usr/bin/env python3
"""Optimize the two-stage cut certificate, without floating-point searches.

For fixed auxiliary factors and block sizes the exact expression is
    A/p + (B + C*p)/q + R/t .
For each candidate power-of-two q the best odd p sits on one of the
two neighbors of sqrt(A*q/C). The search compares exact fractions.
"""

from dataclasses import dataclass
from fractions import Fraction
from math import isqrt, prod

from auxiliary import ETA, certify, params
from certify import digits, require


def radix(t, count):
    return 1 << (((t // 2).bit_length() + count - 1) // count)


@dataclass(frozen=True)
class Schedule:
    n: int
    factors: tuple
    r: int
    m: int
    length: int
    groups: tuple
    shared: bool = True


@dataclass(frozen=True)
class Costs:
    A: int
    B: int
    C: int
    reset: Fraction
    phase_constant: int
    phase_slope: int
    final_phase: int

    def error(self, p, q):
        return Fraction(self.A, p) + Fraction(self.B + self.C * p, q) + self.reset


def costs(s, radix_key):
    n, r, m = s.n, s.r, s.m
    t = prod(s.factors)
    b = 1 << (n.bit_length() // 2)
    c = n // b
    (i, j), (k, l), (u, g), (v, h) = s.groups
    require(
        n == b * c
        and i * j >= b
        and k * l >= 2 * (c - 1)
        and u * g >= 2 * (c - 1)
        and v * h >= b,
        "pass geometry",
    )
    # Collect the ordinary switch, extra inner, input and last block
    # contributions separately, before multiplying by the moduli.
    A = n * 36
    B = C = 0
    slope = n * (2 * n + 1 + 2 * s.length * radix_key) * ETA
    for w in s.factors:
        half = w // 2
        vbound = half if r == 1 else radix(w, r)
        hbound = half if m == 1 else radix(w, m)
        switches = lifts = inputs = last = 0
        for y in (0, 3, 9):
            if not y:
                left = 1
            else:
                low = b * n * vbound * y
                switches += (
                    i * y
                    + r * j * i * n * vbound * y
                    + r * k * low
                    + l * r * k * c * half * low
                )
                left = 2 * r * (c - 1) * c * half * low
            inputs += 2 * left
            z = n * half * left if y else half
            horizontal = 2 * (c - 1) * c * hbound * z
            switches += u * z + m * g * u * c * hbound * z + m * v * horizontal
            lifts += m * v * horizontal
            last += h * v * n * half * 2 * (c - 1) * c * half * z
        A += (n + n * n) * (switches + lifts + inputs)
        scale = t if s.shared else w
        B += (
            n * n * (switches + n * half * inputs)
            + (n + n * n * (1 + scale * ETA)) * last
        )
        C += n * n * (ETA * switches + slope * inputs)
    return Costs(
        A,
        B,
        C,
        Fraction(39 * (n + n * n), t),
        n * (max(s.factors) // 2),
        slope,
        1 + ETA * (t if s.shared else max(s.factors)),
    )


def best_p(s, bits):
    q = 1 << bits
    D = 1 << ((bits + s.length - 1) // s.length)
    e = costs(s, D)
    upper = (q // 2 - 1 - e.phase_constant) // e.phase_slope
    if upper < 3 or e.final_phase >= q // 2:
        return None
    peak = isqrt(e.A * q // e.C)
    lo = min(peak, upper)
    if lo % 2 == 0:
        lo -= 1
    candidates = [p for p in (lo, lo + 2) if 3 <= p <= upper]
    if not candidates:
        return None
    return min((e.error(p, q), p) for p in candidates)


def minimum(s, kappa):
    require(
        Fraction(39 * (s.n + s.n**2), prod(s.factors)) * (1 << kappa) < 1,
        "reset already exceeds target",
    )

    def fits(bits):
        opt = best_p(s, bits)
        return opt is not None and opt[0] * (1 << kappa) < 1

    # Incrementing bits can at most double D, hence does not increase
    # the error at a fixed admissible p. The feasible p range expands.
    low, high = 1, kappa
    while not fits(high):
        low, high = high, 2 * high
    while high - low > 1:
        mid = (low + high) // 2
        if fits(mid):
            high = mid
        else:
            low = mid
    require(fits(high) and not fits(high - 1), "width transition")
    err, p = best_p(s, high)
    # This is only the width of the certificate. The measured code
    # chooses products of NTT primes for both p and q.
    return high, p, err


def example(name):
    from audit_profile import profiles

    if name.startswith("full"):
        a = profiles()[int(name == "full180")]
        s = Schedule(65536, (prod(a.t),), a.forward, a.reverse, a.digits, a.blocks)
        p, q = prod(a.p), prod(a.q)
        check = "182.06" if a.target == 180 else "130.68"
    else:
        n, t, p0, q0, length = params(name)
        p, q = prod(p0), prod(q0)
        s = Schedule(n, t, 1, 1, length, ((16, 16),) * 4)
        a, _ = certify(name)
        check = a.checkpoints[1][0]
    D = 1 << ((q.bit_length() + s.length - 1) // s.length)
    error = costs(s, D).error(p, q)
    require(digits(error) == check, "agreement with independent execution charges")
    return s, p, q, error


def theory(a, r, m, kappa):
    # The same odd primes give distinct prime-power factors throughout.
    # A branch-specific last scale makes the constants uniform in a.
    n, t, *_ = params("residue180")
    factor = []
    for w in t[:a]:
        v = w
        while v**a <= (1 << kappa) * 8 * 39 * (n + n * n):
            v *= w
        factor.append(v)
    require(len(factor) == a, "theory sample size")
    return Schedule(n, tuple(factor), r, m, 2 * a + 8, ((16, 16),) * 4, False)


def main():
    for name, expected in (
        ("full128", 1663),
        ("full180", 1733),
        ("residue128", 830),
        ("residue180", 836),
    ):
        s, p, q, err = example(name)
        bits, opt, epsilon = minimum(s, int(name[-3:]))
        require(bits == expected, "manuscript minimum under a power-of-two q")
        print(
            name,
            "archived (bits p, bits q, exponent)",
            (p.bit_length(), q.bit_length(), digits(err)),
            "optimized (bits p, log q, exponent)",
            (opt.bit_length(), bits, digits(epsilon)),
        )
    for a, r, m in ((1, 1, 1), (1, 3, 4), (1, 8, 8), (4, 1, 1), (7, 1, 1)):
        rate = Fraction(2) + Fraction(4, a) + Fraction(2, a * r) + Fraction(2, a * m)
        gaps = []
        for k in (128, 180, 512, 1024, 2048):
            bits, p, err = minimum(theory(a, r, m, k), k)
            gap = bits - rate * k
            # T_max > U/3 costs at most 2 beta log_2(3) < 13 bits.
            require(gap > -13, "charged-height lower bound")
            gaps.append(round(float(gap), 1))
        print("a,r,m", (a, r, m), "leading coefficient", rate, "additive gaps", gaps)


if __name__ == "__main__":
    main()
