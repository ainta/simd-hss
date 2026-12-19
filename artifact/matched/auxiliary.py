#!/usr/bin/env python3
"""Exact cuts for a fused prefix and for products evaluated modulo auxiliary primes."""

import sys
from dataclasses import dataclass, field
from fractions import Fraction
from math import gcd, prod
from pathlib import Path

from certify import digits, require

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "simd"))
from check import prime

ETA = 21


def factors(n, bits, count):
    result = []
    x = ((1 << bits) - 2) // (2 * n) * (2 * n) + 1 + 2 * n
    while len(result) < count:
        x -= 2 * n
        require(x > 1 << (bits - 1), "split prime width")
        if prime(x):
            result.append(x)
    return tuple(result)


def params(mode):
    if mode in {"full", "fused", "terminal"}:
        n = 65536
        t = factors(n, 55, 4)
        return n, t, t + factors(n, 59, 11), factors(n, 60, 29), 6
    require(mode in {"residue128", "residue180"}, "unknown profile")
    n = 32768
    width, count, l = (42, 4, 7) if mode == "residue128" else (31, 7, 10)
    return n, factors(n, width, count), factors(n, 60, 7), factors(n, 57, 15), l


@dataclass
class Budget:
    n: int
    t: int
    p: int
    q: int
    length: int
    inner: int = 0
    outer: int = 0
    reset: int = 0
    release: int = 0
    dd: int = 0
    switches: int = 0
    extra: int = 0
    checkpoints: list = field(default_factory=list)

    def __post_init__(self):
        require(gcd(self.p * self.t, self.q) == 1, "noise scales must be units")
        bits = (self.q.bit_length() + self.length - 1) // self.length
        self.radix = 1 << bits
        require(
            self.radix ** (self.length - 1) < self.q <= self.radix**self.length,
            "bridge range",
        )

    def bridge(self, half):
        n = self.n
        return (
            n * (half + self.p * (2 * n + 1) * ETA)
            + 2 * self.length * n * self.p * self.radix * ETA
        )

    def dec(self, count, height, phase=None):
        n = self.n
        if phase is None:
            phase = 1 + self.p * ETA
            self.switches += count
        require(2 * phase < self.q, "phase range")
        self.dd += count
        self.inner += count * (n + n * n) * height
        self.outer += count * n * n * phase * height

    def end(self, count, height, offsets, row):
        n = self.n
        self.inner += offsets * (n + n * n) * height
        self.outer += count * (n + n * n * (1 + self.t * ETA)) * row
        self.dd += count
        self.extra += count
        self.switches += count

    def checkpoint(self, target):
        terms = (
            Fraction(self.inner, self.p),
            Fraction(self.outer, self.q),
            Fraction(self.reset, self.t),
            Fraction(self.release, self.p),
        )
        epsilon = sum(terms)
        require(epsilon * (1 << target) < 1, "program failure target")
        self.checkpoints.append(
            (digits(epsilon), self.switches, self.dd, self.dd + self.extra)
        )
        return terms


def certify(mode):
    n, t, p, q, length = params(mode)
    a = Budget(n, prod(t), prod(p), prod(q), length)
    if mode in {"fused", "terminal"}:
        # The input is already an integer lift of I(y).
        T = a.t // 2
        require(a.p % a.t == 0, "terminal projection")
        a.dec(2, 1, a.bridge(T))
        a.dec(2, T, a.bridge(T))
        if mode == "terminal":
            # In the evaluation basis, the slot difference is at most nine.
            a.reset = 9 * n
        else:
            z = n * T * T
            A = 1 << 55
            a.dec(43, z)
            a.dec(4 * 12, 43 * 256 * A * z)
            y = 510 * 256 * A * z
            a.dec(4 * 8, y)
            a.end(32, y, 4 * 8, 8 * n * T * (510 * 256 * T * z))
            a.reset = 9 * (n + n * n)
            a.release = 9 * n
        terms = a.checkpoint(180)
    else:
        require(
            mode in {"residue128", "residue180"},
            "use audit_profile.py for the full schedule",
        )
        goal = int(mode[-3:])
        require(n == 32768, "geometry")
        b, c = 256, 128
        # All four passes have sixteen offsets and sixteen blocks.
        # The inner lift of a group is charged at every use.
        for source, result in [(None, 3), (3, 9), (9, 27)]:
            for modulus in t:
                T = modulus // 2
                if source is None:
                    x = 1
                else:
                    a.dec(16, source)
                    a.dec(16, 16 * n * T * source)
                    x = b * n * T * source
                    a.dec(16, x)
                    a.dec(16, 16 * c * T * x)
                    x *= 2 * (c - 1) * c * T
                a.dec(2, x, a.bridge(T))
                z = T if source is None else n * T * x
                a.dec(16, z)
                a.dec(16, 16 * c * T * z)
                y = 2 * (c - 1) * c * T * z
                a.dec(16, y)
                # Final switches use noise divisible by the full auxiliary
                # product. The weights themselves come from this branch.
                a.end(16, y, 16, 16 * n * T * y)
            a.reset += (n + n * n) * result
            if source:
                a.release += n * result
                terms = a.checkpoint(goal)
    return a, terms


if __name__ == "__main__":
    for name in ("fused", "terminal", "residue128", "residue180"):
        a, bounds = certify(name)
        print(name, "(exponent, switches, DD, outer cuts)", *a.checkpoints)
        print(
            "    inner, outer, joint lift and release",
            *(digits(b) if b else "-" for b in bounds),
        )
