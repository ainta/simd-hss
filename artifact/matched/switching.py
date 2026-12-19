#!/usr/bin/env python3
"""Check the depth tradeoff in asymptotics.tex over a split prime.

This models the authenticated identities on differences. It uses no
decryption, encryption, timing, or probabilistic correctness argument.
"""

from itertools import product
from math import prod

from certify import FACTORS, require

P = 65537


def factorizations(n):
    """Every ordered factorization of a power of two into radices >= 2."""
    if n == 1:
        yield ()
    else:
        v = 2
        while v <= n:
            for tail in factorizations(n // v):
                yield (v, *tail)
            v *= 2


def layer_counts(rs):
    if len(rs) == 1:
        return rs
    return (rs[0], *(2 * v - 1 for v in rs[1:-1]), 2 * (rs[-1] - 1))


def check_layers(rs):
    n = prod(rs)
    m = 2 * n
    psi = pow(3, (P - 1) // m, P)
    require(pow(psi, n, P) == P - 1, "primitive root")
    points = list(product(*(range(r) for r in rs)))
    prefixes = [prod(rs[:i]) for i in range(len(rs))]
    a, j = {}, {}
    for v in points:
        e = v[-1] // 2
        for i, r in enumerate(rs[:-1]):
            e += v[i] * (n // (2 * prefixes[i] * r))
        a[v] = (-1) ** (v[-1] % 2) * pow(5, e, m) % m
        j[v] = sum(b * digit for b, digit in zip(prefixes, v, strict=True))
    require(set(a.values()) == set(range(1, m, 2)), "root order")
    require(set(j.values()) == set(range(n)), "slot order")
    # The columns of M contain evaluations of every basis input. Apply
    # each layer by its distinct Galois ratios, then invert in reverse.
    spectral = {a[v]: [pow(psi, a[v] * k, P) for k in range(n)] for v in points}
    matrix = spectral
    inverse = []
    for i, (r, b, c) in enumerate(zip(rs, prefixes, layer_counts(rs), strict=True)):
        ratio = {}
        backwards = {}
        for v in points:
            scaled = set()
            for digit in range(r):
                w = v[:i] + (digit,) + v[i + 1 :]
                scaled.add(b * a[w] % m)
                g = a[w] * pow(a[v], -1, m) % m
                exponent = b * a[w] * v[i]
                ratio.setdefault(g, {})[a[v]] = pow(psi, -exponent, P) * pow(r, -1, P) % P
                backwards.setdefault(pow(g, -1, m), {})[a[w]] = pow(psi, exponent, P)
            require(
                scaled == {(b * a[v] + d * (m // r)) % m for d in range(r)},
                "scaled root coset",
            )
        require(len(ratio) == len(backwards) == c, "Galois count")
        require(sum(map(len, ratio.values())) == n * r, "stage size")
        matrix = apply(ratio, matrix)
        inverse.append(backwards)
    for v in points:
        require(matrix[a[v]] == [int(k == j[v]) for k in range(n)], "coefficient extraction")
    for layer in reversed(inverse):
        matrix = apply(layer, matrix)
    require(matrix == spectral, "inverse extraction")


def apply(ratios, matrix):
    n = len(matrix)
    out = {u: [0] * n for u in matrix}
    for g, diagonal in ratios.items():
        for u, weight in diagonal.items():
            src = u * g % (2 * n)
            # In the switch s -> s', the required image is sigma_(1/g)(s').
            # Root src therefore sees output key coordinate u.
            require(src * pow(g, -1, 2 * n) % (2 * n) == u, "tag after rotation")
            out[u] = [(z + weight * x) % P for z, x in zip(out[u], matrix[src], strict=True)]
    return out


def check_lower_count():
    for logn in range(2, 21):
        n = 1 << logn
        for depth in range(1, logn + 1):
            b, extra = divmod(logn, depth)
            rs = tuple(1 << (b + int(i < extra)) for i in range(depth))
            terms = layer_counts(rs)
            require(prod(terms) >= n and sum(terms) >= logn, "support growth")
            require(sum(terms) ** depth >= (depth**depth) * n, "fresh-layer lower bound")
            require(sum(terms) ** depth <= ((4 * depth) ** depth) * n, "upper bound")
    for d in (1, 2, 4, 8, 16):
        rs = (1 << (16 // d),) * d
        print(
            f"N=65536 depth={d:2} fresh bound={d * rs[0]:5} direct terms={sum(layer_counts(rs)):5}"
        )


def check_monomials():
    """Encode the actual tensor support both by exponent and by mixed radix."""
    m = prod(t[1] for t in FACTORS)
    degrees = [e - e // p for p, e, *_ in FACTORS]
    n = prod(degrees)
    vectors = list(product(*(t[4] for t in FACTORS)))
    require(len(vectors) == 495 and n == 45360, "tensor support")
    for radix, bound in [
        ([m // t[1] for t in FACTORS], m),
        ([prod(degrees[:i]) for i in range(len(degrees))], n),
    ]:
        slots = [sum(x * w for x, w in zip(v, radix, strict=True)) % bound for v in vectors]
        require(len(set(slots)) == len(slots), "distinct exponents")
        double = {2 * x % bound for x in slots}
        require(len(double) == len(slots), "unique diagonal")
        for a in slots:
            require(all((a + b) % bound not in double for b in slots if a != b), "collision")
    print(f"C2 exponents T={len(vectors)} N={n} M={m} all ordered pairs checked")


if __name__ == "__main__":
    cases = 0
    for power in range(2, 8):
        for radices in factorizations(1 << power):
            check_layers(radices)
            cases += 1
    print(f"{cases} factorizations checked on every basis vector in both directions")
    check_lower_count()
    check_monomials()
