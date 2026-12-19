#!/usr/bin/env python3
"""Exact tests for integer growth between synchronizations in asymptotics.tex."""

from itertools import product

from certify import require


def multiply(x, y):
    n = len(x)
    v = [0] * n
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            v[(i + j) % n] += a * b * (1 if i + j < n else -1)
    return v


def determinant(poly):
    """Determinant of the negacyclic multiplication matrix, by Bareiss."""
    n = len(poly)
    a = [[poly[i - j] if i >= j else -poly[i - j] for j in range(n)] for i in range(n)]
    divisor, sign = 1, 1
    for i in range(n - 1):
        if not a[i][i]:
            k = next(j for j in range(i + 1, n) if a[j][i])
            a[i], a[k] = a[k], a[i]
            sign = -sign
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                step = a[i][i] * a[j][k] - a[j][i] * a[i][k]
                require(step % divisor == 0, "exact elimination")
                a[j][k] = step // divisor
        divisor = a[i][i]
    return sign * a[-1][-1]


def lift(v, t, psi):
    n = len(v)
    require(pow(psi, n, t) == t - 1, "split ring")
    h = t // 2
    u = []
    for j in range(n):
        value = pow(n, -1, t) * sum(x * pow(psi, -(2 * i + 1) * j, t) for i, x in enumerate(v))
        u.append((value + h) % t - h)
    require(evaluate(u, t, psi) == [x % t for x in v], "interpolation")
    return u


def evaluate(poly, t, psi):
    return [
        sum(x * pow(psi, (2 * i + 1) * j, t) for j, x in enumerate(poly)) % t
        for i in range(len(poly))
    ]


def verify(n, t, psi):
    for bits in product([0, 1], repeat=n):
        if not any(bits):
            continue
        s = sum(bits)
        template = lift(bits, t, psi)
        z, det = [1] + [0] * (n - 1), 1
        for k in range(1, 5):
            # Use different integer lifts of the same slot vector in each factor.
            u = [x + ((k + j) % 3 - 1) * t for j, x in enumerate(template)]
            det *= determinant(u)
            z = multiply(z, u)
            require(evaluate(z, t, psi) == list(bits), "bounded slots")
            require(det != 0 and det % (t ** (k * (n - s))) == 0, "divisibility")
            require(determinant(z) == det, "multiplicativity")
            require(det**2 <= (n * max(map(abs, z)) ** 2) ** n, "Hadamard")
    v = [-1] + [1] * (n - 1)
    u = lift(v, t, psi)
    z = [1] + [0] * (n - 1)
    for d in range(1, 17):
        z = multiply(z, u)
        require(evaluate(z, t, psi) == [pow(x, d, t) for x in v], "all slots occupied")
        require((n * max(map(abs, z))) ** 2 >= (n - 1) ** d, "all-nonzero bound")
    print(f"N={n} t={t} {(2**n - 1) * 4} nonzero Boolean prefix checks and 16 signed prefixes")


if __name__ == "__main__":
    for n in (4, 8):
        for t in (17, 97, 17**2, 17 * 97):
            psi = next(x for x in range(2, t) if pow(x, n, t) == t - 1)
            verify(n, t, psi)
    n, t, psi = 8, 17, 3
    u = lift([1] + [0] * (n - 1), t, psi)
    z = [1] + [0] * (n - 1)
    for d in range(1, 17):
        z = multiply(z, u)
        if d in (1, 2, 4, 8, 16):
            print(
                f"N=8 t=17 degree={d:2} peak={max(map(abs, z))} bits={max(map(abs, z)).bit_length()}"
            )
