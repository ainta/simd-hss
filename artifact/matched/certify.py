#!/usr/bin/env python3
"""Integer verification of the Tensor C2 schedule, norms and BKS cut bounds."""

from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
from math import gcd, log2, prod

# Kim 2026/1569 ss5.2 and Table 3. The last column counts nonzero weights.
FACTORS = (
    (3, 81, 56, 6, (0, 2, 3, 7, 8, 10, 15, 19, 21, 24, 25), 54),
    (5, 25, 17, 4, (0, 5, 6, 8, 9), 19),
    (7, 49, 47, 6, (1, 3, 6, 7, 12, 14, 15, 19, 20), 42),
)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def cdf_digest():
    """Independent integer thresholds using 155-digit decimal arithmetic."""
    with localcontext() as ctx:
        ctx.prec = 155
        mass = [Decimal(1)] + [
            2 * (-Decimal(25 * i * i) / 512).exp() for i in range(1, 65)
        ]
        table = [int(sum(mass[:i]) * 2**384 / sum(mass)) for i in range(1, 65)]
        require(table == sorted(set(table)) and table[-1] < 2**384, "CDF precision")
        return sha256(b"".join(c.to_bytes(48, "big") for c in table)).hexdigest()


def tensor_certificate():
    # A prime-power monomial has at most two signs contributing to a
    # fixed output for each first index, hence mu_i <= 2 n_i. Here we
    # compute mu_i exactly by counting the reductions of all products.
    dimensions = [m - m // p for p, m, *_ in FACTORS]
    N = prod(dimensions)
    slots = prod(len(a) for _, _, _, _, a, _ in FACTORS)
    require((N, slots) == (45360, 495), "tensor layout")
    mu = 1
    schedules = []
    for p, m, g, l, A, terms in FACTORS:
        h = m // p
        n = m - h
        require(len({pow(g, i, m) for i in range(n)}) == n and n % l == 0, "BSGS shape")
        require(all(0 <= 2 * a < n for a in A), "guard bands")
        require(
            all(a == b == c for a in A for b in A for c in A if a + b == 2 * c),
            "three-term progressions",
        )

        def reduce_monomial(j, m=m, h=h, n=n):
            j %= m
            return [(j, 1)] if j < n else [(k, -1) for k in range(j - n, n, h)]

        counts = [0] * n
        for a in range(n):
            for b in range(n):
                for k, _ in reduce_monomial(a + b):
                    counts[k] += 1
        mu *= max(counts)
        whole = [[0] * n for _ in range(n)]
        nz = 0
        # Build all V_j as integer matrices on the power basis. This
        # includes the signed coefficient growth of the baby conjugates.
        norms = []
        for j in range(n // l):
            back = pow(g, -j * l, m)
            block = [[0] * n for _ in range(n)]
            for b in range(l):
                u = pow(g, j * l + b, m)
                w = [0] * n
                for a in A:
                    t = 2 * a
                    # m/Phi'_m(X) = X(X^h-1). Use the unsimplified
                    # trace dual expansion, independently of the Go formula.
                    for d in range(t // h + 1, p):
                        for e, sign in ((d + 1, 1), (d, -1)):
                            for k, z in reduce_monomial(back * (t + u * (e * h - t))):
                                w[k] += sign * z
                nz += int(any(w))
                for a in range(n):
                    for v, c in enumerate(w):
                        if c:
                            for k, z in reduce_monomial(v + pow(g, b, m) * a):
                                block[k][a] += c * z
            # V_0 is used locally and needs no distributed rounding.
            if j:
                norms.append(max(sum(map(abs, row)) for row in block))
            for k, row in enumerate(block):
                for v, z in reduce_monomial(pow(g, j * l, m) * k):
                    for i, c in enumerate(row):
                        whole[v][i] += z * c
        require(nz == terms, "projector support")
        require(
            all(
                v == (m if i == k and i in {2 * x for x in A} else 0)
                for k, row in enumerate(whole)
                for i, v in enumerate(row)
            ),
            "projector matrix",
        )
        schedules.append((l - 1, norms))

    # BKS Lemmas 1 and 2, with the coefficient multiplication constant
    # of the powerful basis. A call with input y, |y| <= height, and
    # intended product of height out costs N[(mu*height*noise+1)/D
    # +(out+1)/p]. Bound p and D strictly from below by 2^265.
    P = D = 1 << 265
    err = 64
    ciphertext = (2 * mu + 1) * err
    calls = []

    def dd(y, noise, out):
        calls.append(Fraction(N * (mu * y * noise + 1), D) + Fraction(N * (out + 1), P))

    # Load y, then multiply by x. Dense coefficient bounds suffice.
    for height in (1, 3):
        dd(height, ciphertext, mu * height * 3)
        dd(height, ciphertext, mu * mu * height * 3)

    # Every completed axis eliminates collisions in that axis and
    # contributes a single conductor factor. For any remaining sum
    # index there are at most |A_i| ordered pairs.
    bound = 9 * slots
    for (_, m, _, _, A, _), (babies, norms) in zip(FACTORS, schedules, strict=True):
        for k in [1] * babies + norms:
            dd(bound * k, err, mu * 2 * bound * k)
        bound = bound // len(A) * m
    # Exact combined normalization followed by the global halving.
    dd(9, err, mu * 8 * 9)
    require(len(calls) == 36, "number of decryptions")
    # Include all N coefficients at release.
    eps = sum(calls) + Fraction(N * 10, P * D)
    require(eps * 2**180 < 1, "C2 arithmetic target")
    return mu, schedules, eps


def digits(e):
    v = int(-100 * log2(e))
    require(e**100 * 2**v <= 1 < e**100 * 2 ** (v + 1), "certified exponent")
    return f"{v // 100}.{v % 100:02d}"


def trace_certificate():
    """Paired C1 includes both directional circuits, so also bounds each typed path."""
    # In a power-of-two negacyclic factor mu_1=N_1. The odd factor
    # has at most two contributing second monomials per first index.
    N = 256 * 162
    mu = 256 * (2 * 162)
    err = 64
    ciphertext = (2 * mu + 1) * err
    P = D = 1 << 265
    calls = []

    def dd(y, noise, out):
        calls.append(Fraction(N * (mu * y * noise + 1), D) + Fraction(N * (out + 1), P))

    for h in (1, 3):
        for connector, stretch, sizes in (
            (2 * 3, 1, [2**j for j in range(8)]),
            (6 * 3, 2, [1] + [2 * 3**j for j in range(4) for _ in (0, 1)]),
        ):
            # The trace input has norm <= mu*connector*h. Before each step
            # it is a sum of "size" conjugates of that product.
            z = mu * connector * h
            dd(h, ciphertext, z)
            dd(h, ciphertext, mu * z)
            for size in sizes:
                height = stretch * size * z
                dd(height, err, mu * stretch * height)
    require(len(calls) == 42, "C1 paired BKS calls")
    eps = sum(calls) + Fraction(N * 10, P * D)
    require(eps * 2**180 < 1, "C1 target")
    return eps


def interval_certificate(binary):
    """Worst-case bound for one KLLL load, product and release."""
    n, t, b, p, d, goal = (
        (8192, 32, 1, 82, 89, 40) if binary else (65536, 128, 3, 265, 265, 180)
    )
    active = n - t * t
    P, D = 1 << p, 1 << d
    eligible = [j for j in range(n + 1 - t) if t * j % (n + 1) < n - t * (t - 1)]
    require(len(eligible) >= active and gcd(t, n + 1) == 1, "interval support")
    ciphertext = (2 * active + 1) * 64
    calls = []

    def cost(noise, out):
        calls.append(Fraction(n * (noise + 1), D) + Fraction(n * (out + 1), P))

    for h in (1, b):
        # The encrypted input sums T shifted independent labels. Its error
        # is at most T times the individual bound. The other input has only
        # T active coefficients. AB has at most two colliding pairs per index.
        noise = t * t * h * ciphertext
        height = 2 * h * b
        cost(noise, height)
        cost(noise, n * height)
        for _ in range(t.bit_length() - 1):
            cost(n * 64 * height, n * height)
            height *= 2
        # After dividing by T, the C representation is already diagonal.
        cost(n * 64 * h * b, n * h * b)
    eps = sum(calls) + Fraction(n * (b * b + 1), P * D)
    require(len(calls) == (16 if binary else 20), "interval calls")
    require(eps * 2**goal < 1, "interval target")
    return eps


if __name__ == "__main__":
    mu, s, eps = tensor_certificate()
    print("Tensor C2. Exact multiplication norm", mu)
    for (_, m, *_), (babies, g) in zip(FACTORS, s, strict=True):
        print("Conductor", m, "baby switches", babies, "giant-input norms", g)
    print(
        "36 distributed decryptions including load, one release, -log2(error) >=",
        digits(eps),
    )
    print("Integer CDF SHA256", cdf_digest())
    print(
        "C1 paired, 42 calls plus release, -log2(error) >=", digits(trace_certificate())
    )

    print(
        "Interval control, -log2(error) >=",
        digits(interval_certificate(True)),
        digits(interval_certificate(False)),
    )
