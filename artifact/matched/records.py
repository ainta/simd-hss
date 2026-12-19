#!/usr/bin/env python3
"""Reconstruct the AWS medians, operation counts and per-slot costs from archived logs."""

import argparse
import csv
import subprocess
from datetime import datetime
from hashlib import sha256
from io import StringIO
from math import isfinite, prod
from pathlib import Path
from statistics import median

from auxiliary import certify, factors, params
from certify import (
    digits,
    interval_certificate,
    require,
    tensor_certificate,
    trace_certificate,
)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = HERE / "results"
PAPER = ROOT / "paper/simd.tex"
SUITES = {
    "primary": (
        "4ebf14dd5366e9b6d8e500b0a97a2daebaefdb13",
        "16efea18b16efe4212358efd1ea46d6d1bf75cd3fabea57faa270b495cba6d01",
        "e67619af0f395fa3a048cbf25ef753c7d069570ced0d564a7f9b768d2d40fb84",
        ("ab", "ba", "paired", "tensor", "interval175", "interval", "full"),
    ),
    "shortcut": (
        "c33ca59a0ba4e1671a7693907ae45b1b4fc33df2",
        "00744f7c37977cd005ba55434f33e7e972a10199c4bbda099f5d8a81a75b4300",
        "28beb11c7ffb052039f2d0a854322603fc0ad79aed62c661b44cf12560f29502",
        ("fused", "terminal"),
    ),
    "residues": (
        "37d2b5f7ce98b12a6986221418f71fa4c8498310",
        "db7e5add7420269c13e75e7d38db750a6bd8f4743ef601e44fd8a708ab696897",
        "cb4b391de4208a966086644c0a2b1b593843b75cb1c1571613b4041d49402c3d",
        ("residue128", "residue180"),
    ),
}
# n, slots, tag checks, decoded vectors, public key pairs, pairs per vector.
EXPECTED = {
    "ab": (41472, 162, 21, 2, 18, 4),
    "ba": (41472, 162, 21, 2, 18, 4),
    "paired": (41472, 162, 42, 4, 18, 4),
    "tensor": (45360, 495, 37, 2, 33, 2),
    "interval175": (8192, 32, 16, 2, 7, 64),
    "interval": (65536, 128, 20, 2, 9, 256),
    "full": (65536, 65536, 463, 2, 312, 1),
    "fused": (65536, 65536, 163, 2, 132, 1),
    "terminal": (65536, 65536, 2, 2, 37, 1),
    "residue128": (32768, 32768, 1338, 3, 384, 4),
    "residue180": (32768, 32768, 2337, 3, 411, 7),
}
MATRIX = ((26, 10), (15, 34), (43, 12), (8, 32))
COUNTS = [
    "dd",
    "switches",
    "ct_share",
    "outer",
    "public_components",
    "scalar_components",
    "prep_scalings",
    "inner",
    "resets",
    "refresh",
]


def operations(name):
    # DD, automorphisms, extra outer lifts, public components,
    # public scalar components, preparation, inner lifts, resets, refreshes.
    ab = (10, 8, 0, 2, 0, 0, 0, 0, 9)
    ba = (11, 9, 0, 2, 0, 0, 0, 0, 10)
    base = (2, 0, 0, 0, 0, 18, 2, 0, 0)
    inv = (157, 155, 32, 4592, 48, 18, 172, 1, 0)
    jobs = {
        "ab": [ba, ab],
        "ba": [ab, ba],
        "paired": [(21, 17, 0, 4, 0, 0, 0, 0, 19)] * 2,
        "tensor": [(2, 0, 0, 0, 0, 0, 0, 0, 1), (34, 32, 0, 232, 0, 0, 0, 0, 54)],
        "interval175": [(8, 6, 0, 0, 2, 62, 0, 0, 8)] * 2,
        "interval": [(10, 8, 0, 0, 2, 254, 0, 0, 10)] * 2,
        "full": [inv, (292, 290, 32, 9188, 48, 18, 308, 1, 0)],
        "fused": [base, inv],
        "terminal": [base, base],
    }
    for key, d, r in [("residue128", 4, 7), ("residue180", 7, 10)]:
        jobs[key] = [
            (
                (64 * b + 2) * d,
                64 * b * d,
                16 * d,
                1020 * b * d,
                0,
                3 * r * d,
                (2 + 68 * b) * d,
                1,
                0,
            )
            for b in (1, 2, 2)
        ]
    return [(dd, sw, 2 * dd, dd + more, *rest) for dd, sw, more, *rest in jobs[name]]


def moduli(name):
    if name in {"full", "fused", "terminal", "residue128", "residue180"}:
        return params(name)[1:4]
    if name == "interval175":
        p = factors(8192, 42, 2)
        return (), p, p + factors(8192, 45, 1) + factors(8192, 46, 1)
    n = {"tensor": 99225, "interval": 65536}.get(name, 124416)
    q = factors(n, 54, 10)
    return (), q[:5], q


def parsed(path, name, trial):
    rows = {}
    mods = {}
    for line in path.read_text().splitlines():
        k, *args = line.split()
        if k in ("p", "q", "t"):
            require(k not in mods, "duplicate modulus")
            mods[k] = tuple(map(int, args))
        else:
            fields = dict(part.split("=", 1) for part in args)
            require(len(fields) == len(args), "duplicate field")
            rows.setdefault(k, []).append(fields)
    n, slots, tags, vectors, pairs, inputs = EXPECTED[name]
    target = {"interval175": 40, "residue128": 128}.get(name, 180)
    spec = operations(name)
    matrices = {
        i: pair
        for i, pair in enumerate(MATRIX)
        if name == "full" or name == "fused" and i >= 2
    }
    if vectors == 3:
        matrices = {j: (16, 16) for j in range(4)}
    masks = 2 if name in SUITES["primary"][3] and name != "full" else 0
    sizes = {
        "backend": 1,
        "config": 1,
        "SETUP": 1,
        "verified": 1,
        "server": 2,
        "instruction": len(spec) * 2,
        "matrix": len(matrices),
        "rounding": masks,
        "continuation": 2 * (vectors == 3),
    }
    require(
        {k: len(v) for k, v in rows.items()} == {k: v for k, v in sizes.items() if v},
        "row counts",
    )
    backend = rows["backend"][0]
    require(
        backend
        == {
            "go": "go1.24.4",
            "gomaxprocs": "1",
            "shifts": "aes256ctr" if trial == "aes" else "blake2xb",
        },
        "runtime",
    )
    t, p, q = moduli(name)
    expected = {"p": p, "q": q}
    if t:
        expected["t"] = t
    require(expected == mods, "RNS primes")
    conf = rows["config"][0]
    sizes = (
        n,
        slots,
        prod(t).bit_length() if t else 0,
        prod(p).bit_length(),
        prod(q).bit_length(),
        len(q),
        target,
    )
    require(
        conf["scheme"] == name
        and tuple(
            int(conf[k]) for k in ["n", "slots", "t", "p", "q", "limbs", "bound_target"]
        )
        == sizes,
        "configuration",
    )
    require(
        {
            int(d["id"]): (int(d["baby"]), int(d["giant"]))
            for d in rows.get("matrix", [])
        }
        == matrices,
        "matrix shapes",
    )
    require(
        all(int(d["extra_shifts"]) == 0 for d in rows.get("rounding", [])),
        "extra numerator translations",
    )
    setup = rows["SETUP"][0]
    require(
        (int(setup["public_pairs"]), int(setup["pairs_per_input"])) == (pairs, inputs),
        "pair counts",
    )
    checks = rows["verified"][0]
    require(
        tuple(
            int(checks[k])
            for k in ["tag_checks", "coefficients", "slot_checks", "modulus", "ok"]
        )
        == (tags, n * vectors, slots * (2 if vectors == 3 else 1), 257, 1),
        "audit counters",
    )
    require(int(checks["peak_kib"]) > 0, "memory measurement")

    def cost(row, k):
        u = float(row[k])
        require((u > 0 or u == 0 and k == "prep_s") and isfinite(u), "invalid timer")
        return u

    pair_bytes = 16 * n * len(q)
    obs = {
        "scheme": name,
        "trial": trial,
        "n": n,
        "slots": slots,
        "q_bits": sizes[4],
        "pk_pairs": pairs,
        "vector_pairs": inputs,
        "public_bytes": pairs * pair_bytes,
        "vector_bytes": inputs * pair_bytes,
        "tags": tags,
        "checked_slots": int(checks["slot_checks"]),
        "peak_kib": int(checks["peak_kib"]),
        "constants_s": cost(setup, "constants_s"),
        "keygen_s": cost(setup, "keygen_s"),
        "encrypt_two_s": cost(setup, "encrypt_two_s"),
    }
    obs["setup_s"] = obs["constants_s"] + obs["keygen_s"]
    for k in ("setup", "constants", "keygen", "encrypt_two"):
        obs[k + "_us"] = 1e6 * obs[k + "_s"] / slots
    obs["input_bytes_per_slot"] = obs["vector_bytes"] / slots
    obs["key_bytes_per_slot"] = obs["public_bytes"] / slots
    for i in range(2):
        inst = rows["instruction"][i * len(spec) : (i + 1) * len(spec)]
        for j, (row, calc) in enumerate(zip(inst, spec, strict=True)):
            require((int(row["server"]), int(row["id"])) == (i, j), "instruction order")
            require(
                tuple(int(row[k]) for k in COUNTS) == calc,
                f"arithmetic counts {name} {i} {j}",
            )
        for k, group, wires in [
            ("prefix", "server", inst[:2]),
            ("second", "continuation", inst[2:]),
        ]:
            if not wires:
                continue
            server = rows[group][i]
            require(int(server["id"]) == i, "server index")
            timed = cost(server, "total_s") - cost(server, "audit_s")
            release = cost(server, "release_s")
            prep = sum(cost(z, "prep_s") for z in wires)
            run = sum(cost(z, "eval_s") for z in wires)
            require(
                -1e-6 <= timed - (release + prep + run) < 0.1, "timing decomposition"
            )
            obs[f"{k}{i}_s"] = timed
            obs[f"{k}_output{i}_s"] = release
        for j, op in enumerate(("load", "product", "reuse")[: len(spec)]):
            obs[f"{op}{i}_s"] = cost(inst[j], "eval_s")
            obs[f"{op}_prep{i}_s"] = cost(inst[j], "prep_s")
    for k in list(obs):
        if k.endswith("0_s"):
            root = k[:-3]
            avg = (obs[k] + obs[root + "1_s"]) / 2
            obs[root + "_s"] = avg
            obs[root + "_us"] = 1e6 * avg / slots
    obs["product_ready_us"] = obs["product_us"] + obs["product_prep_us"]
    obs["product_ready_s"] = obs["product_s"] + obs["product_prep_s"]
    return obs


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def hashes(path):
    table = {}
    for line in path.read_text().splitlines():
        key, file = line.split("  ")
        require(
            Path(file).name == file and file not in table and len(key) == 64,
            "digest record",
        )
        table[file] = key
    return table


def suite(d, name, history):
    rev, executable, sources, names = SUITES[name]
    trials = ["1", "2", "3"] + (["aes"] if name == "primary" else [])
    files = {f"{op}-{trial}" for op in names for trial in trials}
    sums = hashes(d / "SHA256SUMS")
    require(
        set(sums)
        == {f"{z}.log" for z in files}
        | {
            "smoke.log",
            "order.txt",
            "hardware.txt",
            "build.txt",
            "inputs.sha256",
            "source.sha256",
        },
        "committed run set",
    )
    for file, key in sums.items():
        require(digest(d / file) == key, f"changed {d.name}/{file}")
    require(sums["source.sha256"] == sources, "build source manifest")
    src = hashes(d / "source.sha256")
    ins = hashes(d / "inputs.sha256")
    require(
        ins
        == {
            "matched": executable,
            "run.sh": src["run.sh"],
            "build.txt": sums["build.txt"],
            "source.sha256": sources,
        },
        "executable identity",
    )
    if history:
        for file, key in src.items():
            raw = subprocess.check_output(
                ["git", "show", rev + ":artifact/matched/" + file], cwd=ROOT
            )
            require(sha256(raw).hexdigest() == key, rev + ":" + file)
    config = (d / "hardware.txt").read_text()
    require(
        all(
            s in config
            for s in (
                "AMD EPYC 9R05",
                "Logical processor 4\n",
                "GOMAXPROCS=1 GOGC=30 GOMEMLIMIT=36GiB",
                "Ubuntu 24.04",
            )
        ),
        "machine",
    )
    build = (d / "build.txt").read_text()
    require(
        all(
            s in build
            for s in (
                "go1.24.4",
                "v6.1.0",
                "CGO_ENABLED=0",
                "GOAMD64=v3",
                "-trimpath=true",
            )
        ),
        "build settings",
    )
    smoke = (d / "smoke.log").read_text()
    require(
        "scheme=full n=256 slots=256" in smoke
        and "tag_checks=129 coefficients=512 slot_checks=256" in smoke
        and smoke.endswith("ok=1\n"),
        "smoke",
    )
    lines = (d / "order.txt").read_text().splitlines()
    require(len(lines) == 2 * len(files), "serial trial count")
    last = None
    for i, line in enumerate(lines):
        date, state, job = line.split()
        time = datetime.strptime(date, "%Y-%m-%dT%H:%M:%SZ")
        require(last is None or time >= last, "trial ordering")
        last = time
        if i % 2 == 0:
            require(job in files and state == "started", "trial start")
            current = job
        else:
            require(state == "completed" and current == job, "trial ended")
            files.remove(job)
    require(not files, "missing trial")
    rows = []
    for op in names:
        for trial in trials:
            path = d / f"{op}-{trial}.log"
            row = parsed(path, op, trial)
            rows.append(row)
    return rows


def summaries(rows):
    out = {}
    for name in EXPECTED:
        records = [o for o in rows if o["scheme"] == name and o["trial"] != "aes"]
        if not records:
            continue
        require(len(records) == 3, "median size")
        summary = {
            k: median(o[k] for o in records)
            for k in records[0]
            if k not in ("trial", "scheme")
        }
        for k in ("product_s", "prefix_s", "product_us", "prefix_us"):
            summary[k + "_min"] = min(o[k] for o in records)
            summary[k + "_max"] = max(o[k] for o in records)
        ctrl = [o for o in rows if o["scheme"] == name and o["trial"] == "aes"]
        if ctrl:
            for k in ("product_us", "prefix_us", "product_s", "prefix_s"):
                summary["aes_" + k] = ctrl[0][k]
        out[name] = {"scheme": name, **summary}
    return out


def csv_text(records):
    stream = StringIO()
    keys = list(dict.fromkeys(k for d in records for k in d))
    writer = csv.DictWriter(stream, fieldnames=keys, lineterminator="\n")
    writer.writeheader()
    for d in records:
        writer.writerow(
            {k: f"{v:.9f}" if isinstance(v, float) else v for k, v in d.items()}
        )
    return stream.getvalue()


def certificates():
    eps = trace_certificate()
    result = {
        "tensor": digits(tensor_certificate()[2]),
        **{s: digits(eps) for s in ("ab", "ba", "paired")},
        **{
            s: digits(interval_certificate(s == "interval175"))
            for s in ("interval175", "interval")
        },
    }
    # audit_profile.py is the independent check for both original
    # 65,536 schedules. Its first bound is the matched program.
    from audit_profile import certify as original
    from audit_profile import profiles

    result["full"] = original(profiles()[1])[0]
    for s in ("terminal", "fused", "residue128", "residue180"):
        a, _ = certify(s)
        op = operations(s)
        for end, (bound, sw, cuts, outer) in enumerate(a.checkpoints, 2):
            require(
                tuple(sum(v[i] for v in op[:end]) for i in (1, 0, 3))
                == (sw, cuts, outer),
                "exact cut counts",
            )
            if end == 2:
                result[s] = bound
    return result


def latex_values(values):
    """Only the small-ring controls in the appendix come from the 2026-12-14 run."""
    commands = []
    for scheme, name in (("residue128", "Four"), ("residue180", "Seven")):
        ms = values[scheme]["product_us"] / 1000
        commands.append(r"\newcommand{\slot" + name + "}{" + f"{ms:.3f}" + "}")
    return {"matched-values": "\n".join(commands)}


def update(path, data, write):
    if write:
        path.write_text(data)
    else:
        require(path.read_text() == data, f"generated data differ in {path.name}")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--verify-git",
        action="store_true",
        help="also read the three source trees from Git history",
    )
    cli.add_argument(
        "--write",
        action="store_true",
        help="regenerate both CSVs and manuscript values",
    )
    cli.add_argument(
        "--show",
        action="store_true",
        help="display LaTeX without reading or writing the generated files",
    )
    args = cli.parse_args()
    rows = []
    for s in SUITES:
        rows.extend(suite(DATA / s, s, args.verify_git))
    require(
        len(rows) == 40
        and len({digest(DATA / s / "hardware.txt") for s in SUITES}) == 1,
        "number of runs and hardware",
    )
    values = summaries(rows)
    eps = certificates()
    for name, d in values.items():
        d["prefix_error_exponent"] = eps[name]
        print(
            name,
            "product and prefix in us per slot",
            *(round(d[k], 3) for k in ("product_us", "prefix_us")),
            "error exponent",
            eps[name],
        )
    blocks = latex_values(values)
    if args.show:
        for data in blocks.values():
            print(data)
        return
    before = PAPER.read_text()
    after = before
    for label, block in blocks.items():
        start = f"% BEGIN GENERATED {label}\n"
        stop = f"% END GENERATED {label}"
        require(after.count(start) == after.count(stop) == 1, "manuscript markers")
        left, right = after.split(start)
        after = left + start + block + "\n" + stop + right.split(stop)[1]
    update(DATA / "trials.csv", csv_text(rows), args.write)
    update(DATA / "summary.csv", csv_text(list(values.values())), args.write)
    update(PAPER, after, args.write)
    print("Verified 40 measured runs plus three short tests on the same host.")


if __name__ == "__main__":
    main()
