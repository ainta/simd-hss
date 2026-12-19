#!/usr/bin/env python3
"""Audit the two-pass linear maps, complete execution logs and manuscript tables."""

import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from math import gcd, isclose, isfinite, log2, prod, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[1] / "paper/simd.tex"
RESULTS = HERE / "results"


def check(condition, message):
    if not condition:
        raise ValueError(message)


def prime(p):
    """Deterministic Miller--Rabin for these unsigned 64-bit primes."""
    if not 2 < p < 2**61 or not p % 2:
        return False
    d = p - 1
    while d % 2 == 0:
        d //= 2
    for base in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if base % p == 0:
            continue
        x = pow(base, d, p)
        if x == 1:
            continue
        k = d
        while x != p - 1 and k < p - 1:
            k *= 2
            x = x * x % p
        if k == p - 1:
            return False
    return True


def layout(n):
    b = 1 << (n.bit_length() // 2)
    c = n // b
    rows = {}
    for exponent in range(n // 2):
        a = pow(5, exponent, 2 * n)
        for u in (a, 2 * n - a):
            rows[u] = exponent // (c // 2)
    check(len(rows) == n, "root enumeration")
    cols = {u: u // 2 % c for u in rows}
    slots = {u: rows[u] + b * cols[u] for u in rows}
    check(set(slots.values()) == set(range(n)), "slot permutation")
    return b, c, rows, cols, slots


def check_basis(n):
    # Direct matrix arithmetic over a product of two split primes.
    # The test is independent of the C++ NTT, coefficient lifts and word sizes.
    p0, p1 = 7681, 12289
    t = p0 * p1

    def root(p):
        return next(x for x in range(2, p) if pow(x, n, p) == p - 1)

    psi = (root(p0) * p1 * pow(p1, -1, p0) + root(p1) * p0 * pow(p0, -1, p1)) % t
    b, c, row, col, slot = layout(n)
    roots = sorted(row)
    vset = {pow(5, i * c // 2, 2 * n) for i in range(b)}
    hset = {
        s * pow(5, i, 2 * n) % (2 * n)
        for i in range(1 - c // 2, c // 2)
        for s in (1, -1)
    }

    def entries(vertical, inverse):
        table = {}
        for a in roots:
            table[a] = {}
            for u in roots:
                if (col if vertical else row)[a] != (col if vertical else row)[u]:
                    continue
                i, j = (a, u) if inverse else (u, a)
                exponent = j * row[i] if vertical else (2 * col[j] + 1) * b * col[i]
                v = pow(psi, exponent, t)
                table[a][u] = pow(v * (b if vertical else c), -1, t) if inverse else v

        support = {pow(a, -1, 2 * n) * u % (2 * n) for a in roots for u in table[a]}
        check(support == (vset if vertical else hset), "Galois diagonal support")
        if not vertical:
            for g in support:
                diagonal = [table[a].get(a * g % (2 * n), 0) for a in roots]
                check(diagonal == diagonal[:c] * b, "horizontal subring support")
        return table

    def apply(table, x):
        return {
            a: sum(x[u] * v for u, v in terms.items()) % t for a, terms in table.items()
        }

    iv, ih, fh, fv = (
        entries(*args)
        for args in ((True, True), (False, True), (False, False), (True, False))
    )
    for i in range(n):
        basis = {a: pow(psi, a * i, t) for a in roots}
        unit = apply(ih, apply(iv, basis))
        check(unit == {a: int(slot[a] == i) for a in roots}, "coefficient to slot")
        check(apply(fv, apply(fh, unit)) == basis, "slot to coefficient")


def shape(n, vertical, inputs=1, outputs=1):
    b = 1 << (n.bit_length() // 2)
    c = n // b
    length, signs = (b, 1) if vertical else (c - 1, 2)
    terms = length * signs

    def outer(w):
        return signs * ((length + w - 1) // w)

    def price(w):
        return (
            w * inputs + outer(w) * outputs,
            abs(w - round(sqrt(terms))),
        )

    width = min(range(1, length + 1), key=price)
    return terms, n if vertical else c, width, outer(width)


def bound(n, t, p, q, stages, cfg):
    # Integer sums over decryption inputs, before either centered lift.
    s = base = prelift = terminal = 0
    T = t // 2
    channels = int(cfg.get("channels", 1))
    forward = int(cfg.get("forward", 1))
    check((forward, channels) in ((1, 1), (1, 2), (3, 4)), "channel schedule")
    beta_bits = int(cfg.get("forward_radix_bits", 0))
    check(
        beta_bits == ((T.bit_length() + forward - 1) // forward if forward > 1 else 0),
        "interpolation radix",
    )
    B = 1 << beta_bits
    radix_bits = int(cfg.get("radix_bits", 0))
    check(
        radix_bits
        == ((T.bit_length() + channels - 1) // channels if channels > 1 else 0),
        "split radix",
    )
    A = 1 << radix_bits
    eta, digits, w = (int(cfg[name]) for name in ("eta", "digits", "digit_bits"))
    check(w == ((q.bit_length() + digits - 1) // digits), "digit width")
    check(
        eta == 21 and digits == {1: 4, 2: 7, 4: 6}[channels], "error/bridge parameters"
    )

    def step(z, spec):
        nonlocal s
        terms, support, babies, giants = spec
        s += babies * z
        s += giants * (babies * support * T * z)
        return terms * support * T * z

    for h in (None, 3, 9):
        if h is None:
            z = 1
        elif forward == 1:
            z = step(step(h, stages[0]), stages[1])
        else:
            mv, cv, bv, gv = stages[0]
            mh, ch, bh, gh = stages[1]
            low = mv * cv * B * h
            s += bv * h + forward * gv * bv * cv * B * h
            s += forward * bh * low + gh * bh * forward * ch * T * low
            z = forward * mh * ch * T * low
        base += 2 * z
        product = T if h is None else n * z * T
        if channels == 1:
            step(step(product, stages[2]), stages[3])
        else:
            mh, ch, bh, gh = stages[2]
            _, cv, bv, gv = stages[3]
            # Each channel of H^-1 has coefficients bounded by A.
            small = product * mh * ch * A
            s += (
                bh * product
                + channels * gh * bh * ch * A * product
                + channels * bv * small
            )
            prelift += channels * bv * small
            # Exact channel recombination restores the original coefficient bound.
            terminal += gv * bv * cv * T * (product * mh * ch * T)

    fs = 1 + p * eta
    fb = n * (T + p * (2 * n + 1) * eta) + 2 * digits * n * p * (1 << w) * eta
    check(q > 2 * max(fs, fb), "phase width")
    error = (
        Fraction((n + n * n) * (s + base + prelift) + n * (9 + 27), p)
        + Fraction(
            n * n * (s * fs + base * fb + terminal * (1 + t * eta)) + n * terminal, q
        )
        + Fraction((n + n * n) * (3 + 9 + 27), t)
    )
    check(error < Fraction(1, 1 << int(cfg["kappa"])), "arithmetic failure target")
    check(
        isclose(log2(error), float(cfg["log2_epsilon"]), abs_tol=1e-8), "printed error"
    )
    exponent = int(-100 * log2(error))
    # Certify both rounding directions without relying on a floating-point log.
    ratio = error**100 * 2**exponent
    check(ratio <= 1 < 2 * ratio, "rounded exponent")
    return f"{exponent // 100}.{exponent % 100:02d}"


def parsed(path):
    data = defaultdict(list)
    moduli = {}
    for line in path.read_text().splitlines():
        name, *words = line.split()
        if name in {"t", "p", "q"}:
            check(name not in moduli, "duplicate modulus")
            moduli[name] = list(map(int, words))
        else:
            row = dict(pair.split("=", 1) for pair in words)
            check(len(row) == len(words), "duplicate field")
            data[name].append(row)

    check(
        set(data)
        == {
            "config",
            "matrix",
            "verified_lifts",
            "setup",
            "instruction",
            "server",
            "verified",
        },
        "record types",
    )
    (cfg,) = data["config"]
    n = int(cfg["n"])
    check(4 <= n <= 65536 and n & (n - 1) == 0, "dimension")
    check(cfg["flat"] == cfg["add"] == "0", "expected grouped multiplication program")
    for name in ("t", "p", "q"):
        a = moduli[name]
        check(
            len(a) == len(set(a)) and all(i % (2 * n) == 1 and prime(i) for i in a),
            "distinct split primes",
        )
        check(prod(a).bit_length() == int(cfg[name]), f"{name} width")
    t, p, q = (prod(moduli[k]) for k in ("t", "p", "q"))
    check(p % t == 0 and gcd(p, q) == 1, "base compatibility")
    forward = int(cfg.get("forward", 1))
    reverse = int(cfg.get("channels", 1))
    stages = [
        shape(n, True, outputs=forward),
        shape(n, False, inputs=forward),
        shape(n, False, outputs=reverse),
        shape(n, True, inputs=reverse),
    ]
    for name, s, v in zip(
        ("IV", "IH", "FH", "FV"), stages, data["matrix"], strict=True
    ):
        check(
            v["name"] == name
            and tuple(int(v[k]) for k in ("diagonals", "baby", "giant"))
            == (s[0], s[2], s[3]),
            "matrix schedule",
        )
    exponent = bound(n, t, p, q, stages, cfg)
    d = int(cfg["digits"])
    offsets = [a + b for _, _, a, b in stages]
    pairs = 2 * sum(offsets) + sum(offsets[2:])
    offsets[0] += (forward - 1) * stages[0][3]
    offsets[1] += (forward - 1) * stages[1][2]
    offsets[2] += (reverse - 1) * stages[2][3]
    offsets[3] += (reverse - 1) * stages[3][2]
    load_switches = sum(offsets[2:])
    switches = sum(offsets)
    total = 2 * switches + load_switches
    load_public = reverse * stages[2][0] + stages[3][0]
    public = load_public + forward * sum(z[0] for z in stages[:2])
    extra_lifts = stages[3][3] if reverse > 1 else 0
    recombinations = (reverse - 1) * stages[3][2]
    (setup,) = data["setup"]
    check(
        int(setup["tag_keys"]) == 24
        and int(setup["public_ciphertexts"]) == 1 + pairs + 9 * d
        and setup["input_ciphertexts"] == "1",
        "public material",
    )
    (lifts,) = data["verified_lifts"]
    check(lifts == {"pairs": "4", "exact": "1"}, "CRT check")
    instr = data["instruction"]
    check(len(instr) == 6 and len(data["server"]) == 2, "both parties")
    for i, obj in enumerate(instr):
        phase = i % 3
        sw = switches if phase else load_switches
        check(int(obj.get("value_lifts", 0)) == extra_lifts, "final q-to-t value lifts")
        # The first two-channel recording predates this explicit field.
        if "recombinations" in obj or "forward" in cfg:
            check(int(obj["recombinations"]) == recombinations, "scalar recombinations")
        observed = [
            int(obj[k])
            for k in (
                "party",
                "id",
                "switches",
                "ct_share",
                "outer",
                "public_mul",
                "scalings",
            )
        ]
        check(
            observed
            == [
                i // 3,
                phase,
                sw,
                2 * sw + 4,
                sw + 2 + extra_lifts,
                public if phase else load_public,
                3 * d,
            ],
            "instruction counts",
        )
    for i, obj in enumerate(data["server"]):
        check(int(obj["party"]) == i, "server index")
        values = [float(obj[k]) for k in ("total_s", "trace_s")]
        values += [
            float(r[k])
            for r in instr[3 * i : 3 * i + 3]
            for k in ("prepare_s", "eval_s")
        ]
        check(all(isfinite(v) and v > 0 for v in values), "server durations")
        charged = sum(
            float(r["eval_s"]) + float(r["prepare_s"]) for r in instr[3 * i : 3 * i + 3]
        ) + float(obj["trace_s"])
        check(charged <= float(obj["total_s"]) + 1e-7, "server total")
    (verified,) = data["verified"]
    checks = total + 16 + 3 * (reverse - 1) + 2 * (forward - 1)
    check(
        int(verified.get("streamed_checks", 0)) == (checks if forward > 1 else 0)
        and int(verified["tag_checks"]) == checks
        and int(verified["slot_checks"]) == 2 * n
        and verified["modulus"] == "257"
        and verified["ok"] == "1"
        and int(verified["peak_kib"]) > 0
        and 0 < float(verified["audit_s"]) < float("inf"),
        "output checks",
    )
    durations = [float(setup[k]) for k in ("constants_s", "keygen_s", "encrypt_two_s")]
    durations += [float(instr[i][k]) for i in (1, 4) for k in ("prepare_s", "eval_s")]
    check(all(isfinite(v) and v > 0 for v in durations), "invalid duration")
    widths = [
        f"{n:,}",
        cfg["t"],
        cfg["p"],
        cfg["q"],
        f"{switches:,}",
        f"{public:,}",
        exponent,
    ]
    times = [f"{n:,}", cfg["q"]] + [f"{v:.3f}" for v in durations]
    return (n, int(cfg["kappa"]), forward, reverse), widths, times


def comparison(logs):
    """Normalize the cost units to those in Kim's Table 2."""
    rows = {}
    for (n, _, r, m), widths, _ in logs:
        label = "Two stages" if m == 1 else f"Split $({r},{m})$"
        switches, products = (int(z.replace(",", "")) for z in widths[4:6])
        extra = shape(n, True, inputs=m)[3] if m > 1 else 0
        values = (
            n,
            n,
            1,
            switches,
            2 * switches + 4,
            switches + 2 + extra,
            2 * products,
        )
        row = [label] + [f"{v:,}" for v in values]
        check(
            rows.setdefault((n, r, m), row) == row, "inconsistent per-schedule counts"
        )
    return list(rows.values())


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--write",
        action="store_true",
        help="regenerate the paper rows and file manifest",
    )
    cli.add_argument(
        "--run", type=Path, help="check one full program log without editing the paper"
    )
    args = cli.parse_args()
    for d in range(2, 8):
        check_basis(1 << d)
    print("Checked both transforms on every basis vector in degrees 4 through 128.")
    if args.run:
        print(*parsed(args.run)[1], sep="  ")
        return
    paths = sorted(RESULTS.glob("*.log"))
    check(paths, "no run logs")
    logs = sorted(parsed(path) for path in paths)
    check(len({key for key, _, _ in logs}) == len(logs), "duplicate parameter settings")
    original = PAPER.read_text()
    tex = original
    tables = {
        "spectral-counts": comparison(logs),
        "spectral-widths": [row[1] for row in logs],
    }
    for name, values in tables.items():
        rows = "\n".join(" & ".join(row) + r" \\" for row in values)
        a, b = f"% BEGIN GENERATED {name}\n", f"\n% END GENERATED {name}"
        check(tex.count(a) == tex.count(b) == 1, "TeX markers")
        tex = tex[: tex.index(a) + len(a)] + rows + tex[tex.index(b) :]
    paths.append(RESULTS / "host.txt")
    sums = "".join(
        f"{sha256(path.read_bytes()).hexdigest()}  {path.name}\n" for path in paths
    )
    manifest = RESULTS / "SHA256SUMS"
    if args.write:
        PAPER.write_text(tex)
        manifest.write_text(sums)
    else:
        check(manifest.read_text() == sums, "log manifest changed")
        check(original == tex, "manuscript tables changed")
    print(
        f"Verified {len(logs)} public-key HSS records, exact rational error bounds and paper tables."
    )


if __name__ == "__main__":
    main()
