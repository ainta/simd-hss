#!/usr/bin/env python3
"""Audit a run of measure.py and recover per-server, per-occupied-slot results.

Default: check the complete AWS archive and regenerate all CSVs in memory.
--write replaces derived CSVs only. Use --run DIR to check a new run.
For --run the selected suites must have been run in the specified order.
"""

import argparse
import csv
import re
from collections import defaultdict
from datetime import datetime
from functools import cache
from hashlib import sha256
from io import StringIO
from math import isfinite, prod
from pathlib import Path
from statistics import median

import assigned
import measure
import records
from auxiliary import certify
from bounds import certify_schedule, exponent, log_bound, permutation_bound
from certify import interval_certificate, require, tensor_certificate, trace_certificate

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "aws-20261218"
RELEASE = "e1cc3212dbd6dce3f6eed02e08c94f8d2a4c16584d60a3d65dbfbc218208bdd6"
ASSIGNED = "589be986cd2a76aaa785f0b24514762efa903c6222f7a2e41c17f928542cc706"
PREVIOUS = "db7e5add7420269c13e75e7d38db750a6bd8f4743ef601e44fd8a708ab696897"
OLD = {"full": "old-full", "fused": "old-fused", "tensor": "old-c2"}
TIMERS = ["program", "mul", "mul_ready", "prep", "release", "common", "eval", "prefix"]
FIELDS = [
    "setup_s",
    "setup_us",
    "fresh_cpu_us",
    "constants_s",
    "dealer_s",
    "client_s",
    "client_us",
    "program_s",
    "program0_s",
    "program1_s",
    "peak_kib",
    "audit_s",
]
META = [
    "slots",
    "n",
    "q_bits",
    "p_bits",
    "t_bits",
    "branches",
    "target",
    "certified_bits",
    "inner_bits",
    "outer_bits",
    "reset_bits",
    "ideal_ctr_bits",
    "switches",
    "base_products",
    "dd",
    "ct_share",
    "outer",
    "public_components",
    "prep_scalings",
    "mul_switches",
    "public_bytes",
    "unit_bytes",
    "input_bytes",
    "input_B_slot",
    "fresh_B_slot",
    "output_vectors",
    "tag_checks",
    "boundaries",
    "resets",
]


def parse(text):
    """Read key=value logs including Go's space-delimited integer arrays."""
    rows = defaultdict(list)
    for line in text.splitlines():
        head, _, tail = line.partition(" ")
        if head in ("p", "q", "t"):
            rows[head].append(tuple(map(int, tail.split())))
            continue
        if head.startswith("step="):
            head, tail = "step", line
        items = re.findall(r"(\w+)=(\[[^]]*\]|\S+)", tail)
        require(" ".join(f"{k}={v}" for k, v in items) == tail and items, f"malformed {head}")
        entry = {}
        for key, val in items:
            require(key not in entry, "duplicate key")
            if val.startswith("["):
                val = list(map(int, val[1:-1].split()))
            elif val in ("true", "false"):
                val = val == "true"
            elif key.endswith("_s") or key in ("approx_log2", "us_per_slot"):
                val = float(val)
                require(isfinite(val) and (key == "approx_log2" or val >= 0), "invalid timer")
            elif val.isdecimal():
                val = int(val)
            entry[key] = val
        rows[head].append(entry)
    require(text.splitlines()[-1].startswith("verified "), "missing final verification")
    return rows


def one(rows, key):
    require(len(rows[key]) == 1, f"expected exactly one {key}")
    return rows[key][0]


def same(values):
    require(len(set(values)) == 1, f"values differ {values}")
    return values[0]


def check_time(x, y, tol=2e-8):
    require(abs(x - y) < tol, f"timer mismatch {x} vs {y}")


@cache
def comparison_bits(name):
    if name in ("ab", "ba", "paired"):
        return exponent(trace_certificate())
    if name == "tensor":
        return exponent(tensor_certificate()[-1])
    if name in ("interval", "interval175"):
        return exponent(interval_certificate(name == "interval175"))
    if name == "fused":
        return exponent(sum(certify(name)[1]))
    # The historical full proof covers two products, whereas the timed prefix
    # stops after one. Retain its original (weaker) target as a lower bound.
    require(name == "full", "unknown historical schedule")
    return 180


def baseline(rows, op, tuned, meta, specialized=False):
    cfg = one(rows, "config")
    setup = one(rows, "SETUP")
    end = one(rows, "verified")
    n, slots, tags, vectors, pairs, inputs = records.EXPECTED[op]
    if tuned and op in ("ab", "ba"):
        inputs = 2
    if specialized:
        pairs, tags = {"ab": (9, 11), "ba": (10, 12), "paired": (18, 23)}[op]
    require((cfg["scheme"], cfg["slots"], cfg["n"]) == (op, slots, n), "baseline dimensions")
    require((setup["public_pairs"], setup["pairs_per_input"]) == (pairs, inputs), "public pairs")
    require(
        (end["tag_checks"], end["coefficients"], end["slot_checks"]) == (tags, vectors * n, slots),
        "baseline audit",
    )
    for key, factors in zip("tpq", records.moduli(op), strict=True):
        if factors:
            require(
                one(rows, key) == factors and cfg[key] == prod(factors).bit_length(), "split primes"
            )
        else:
            require(not rows[key] and cfg[key] == 0, "unexpected modulus")
    if op not in ("full", "fused"):
        require(
            len(rows["rounding"]) == 2 and all(a["extra_shifts"] == 0 for a in rows["rounding"]),
            "exceptional shifts",
        )
    expected = records.operations(op)
    if specialized:
        load_dd = 4 if op == "paired" else 2
        expected[0] = (load_dd, 0, 2 * load_dd, load_dd, 0, 0, 0, 0, 0, load_dd)
    require(len(rows["instruction"]) == 4, "instruction count")
    steps = [[], []]
    for idx, row in enumerate(rows["instruction"]):
        who, j = divmod(idx, 2)
        spec = list(expected[j])
        if tuned:
            spec[-1] = spec[0]  # scalar shift once per numerator
        require((row["server"], row["id"]) == (who, j), "instruction order")
        require([row[k] for k in records.COUNTS] == spec, "instruction counts")
        steps[who].append(row)
    pub = 16 * n * len(one(rows, "q"))
    require(cfg["limbs"] == len(one(rows, "q")), "RNS limbs")
    unit = (
        16 * n * len(one(rows, "p"))
        if op in ("full", "fused")
        else pub * (1 + (op in ("ab", "ba", "paired")))
    )
    if specialized:
        unit = pub
    target = 40 if op == "interval175" else 180
    require(cfg["bound_target"] == target <= comparison_bits(op), "baseline target")
    meta.update(
        n=n,
        slots=slots,
        p_bits=cfg["p"],
        q_bits=cfg["q"],
        t_bits=cfg["t"],
        target=target,
        certified_bits=comparison_bits(op),
        public_bytes=pub * pairs,
        input_bytes=2 * inputs * pub,
        unit_bytes=unit,
        output_vectors=1,
        tag_checks=tags,
        boundaries=vectors,
        peak_kib=end["peak_kib"],
        constants_s=setup["constants_s"],
        dealer_s=setup["keygen_s"],
        setup_s=setup["constants_s"] + setup["keygen_s"],
        client_s=setup["encrypt_two_s"],
        audit_s=sum(u["audit_s"] for u in rows["server"]),
        common_s=0.0,
    )
    for k in (
        "switches",
        "dd",
        "ct_share",
        "outer",
        "public_components",
        "prep_scalings",
        "resets",
    ):
        meta[k] = sum(z[k] for z in steps[0])
    meta["base_products"] = (meta["dd"] - meta["switches"]) // 2
    return steps, 1 if op != "fused" else None


def reference(rows, meta):
    cfg = one(rows, "config")
    info = one(rows, "log")
    n = cfg["n"]
    sw = info["switches_per_instruction"]
    require(
        (n, cfg["slots"], cfg["q"], cfg["p"], cfg["t"], cfg["images"])
        == (1024, 1024, 7680, 3760, 220, 47),
        "log profile",
    )
    require(
        (info["products"], info["dense"], info["resets"], info["upper"]) == (1, 26, 1, sw),
        "log declarations",
    )
    err = log_bound(n, sw)
    bits = exponent(err)
    meta["ideal_ctr_bits"] = exponent(permutation_bound(err, n, 128, one(rows, "cost"), 1))
    require(cfg["certified_bits"] == bits >= 180, "logarithmic bound")
    require(
        (meta["switches"], meta["dd"], meta["public_components"], meta["resets"])
        == (2 * sw, 2 * sw + 4, 104, 2),
        "log counts",
    )
    require(
        cfg["input_bytes_per_slot"] == 64 * 128 and meta["public_bytes"] == 48 * 16 * 128 * n,
        "log bytes",
    )
    meta.update(
        n=n,
        slots=n,
        p_bits=cfg["p"],
        q_bits=cfg["q"],
        t_bits=cfg["t"],
        branches=1,
        target=180,
        certified_bits=bits,
        input_bytes=n * cfg["input_bytes_per_slot"],
        output_vectors=1,
        tag_checks=2,
        boundaries=2,
        base_products=2,
    )
    require([v["server"] for v in rows["reference"]] == [0, 1], "reference order")
    end = one(rows, "verified")
    require(end["boundaries"] == 2 and end["slots"] == n, "reference checks")
    return [
        [{"eval_s": r[x], "prep_s": 0.0, "switches": sw} for x in ("load_s", "product_s")]
        for r in rows["reference"]
    ], 1


def full(rows, cmd, meta):
    end = one(rows, "verified")
    schedule = one(rows, "schedule")
    cfg = {**schedule, **one(rows, "plan"), **one(rows, "estimate")}
    for flag, key, reverse in [
        ("-direct", "direct", False),
        ("-output-only", "output_only", False),
        ("-universal", "per_level", True),
        ("-again", "again", False),
    ]:
        require(cfg[key] == ((flag in cmd) ^ reverse), "CLI flag " + flag)
    require("-min-switches" not in cmd or not schedule["weighted"], "unweighted switch count")
    op = cfg["op"]
    signed = op == "product"
    require(op == cmd[0] and cfg["bits"] == (3 if signed else 16), "task")
    if signed:
        require(
            one(rows, "data")
            == {"domain": "signed", "minimum": "-3", "maximum": 3, "distribution": "uniform"},
            "signed domain",
        )
        require(
            cfg["blocks"] == ([2, 1] if cfg["again"] else [1, 1] if "dense" in cmd else [2]),
            "memory schedule",
        )
    else:
        require(cfg["window"] == int(cmd[cmd.index("-window") + 1]), "digit width")
        require(cfg["threshold"] == (42405 if op == "compare" else 0), "threshold")
        if op == "compare":
            require(end["ones"] == 42405, "complete unsigned input range")
    for k in ("outer", "switches", "public_components", "public_bytes"):
        require(meta[k] == cfg[k], "predicted " + k)
    for k in ("prep_scalings", "resets"):
        cfg[k] = meta[k]
    cfg["units_per_server_B"] = meta["unit_bytes"]
    parts = certify_schedule(cfg)
    upper = permutation_bound(sum(parts), cfg["n"], 29, one(rows, "cost"), 1 + cfg["again"])
    meta["ideal_ctr_bits"] = exponent(upper)
    require(meta["ideal_ctr_bits"] >= cfg["target"], "ideal CTR target")
    require(
        end["internal_tags"] > 0
        and end["boundaries"] == (67 if op == "private" else sum(cfg["blocks"])),
        "boundary checks",
    )
    for k in (
        "n",
        "p_bits",
        "q_bits",
        "t_bits",
        "branches",
        "target",
        "certified_bits",
        "base_products",
    ):
        meta[k] = cfg[k]
    meta.update(
        inner_bits=exponent(parts[0]),
        outer_bits=exponent(parts[1]),
        reset_bits=exponent(parts[2]),
        input_bytes=cfg["n"] * cfg["input_bytes_per_slot"],
        slots=cfg["n"],
        tag_checks=end["internal_tags"],
        boundaries=end["boundaries"],
        output_vectors=1 + cfg["again"],
    )
    require(len(rows["step"]) == 2 * sum(cfg["blocks"]), "step count")
    steps = [[], []]
    j = 0
    for i, length in enumerate(cfg["blocks"]):
        for position in range(length):
            for who in range(2):
                row = rows["step"][2 * j + who]
                expected = (
                    j + 1,
                    i + 1,
                    who,
                    i > 0 and position == 0,
                    position + 1 == length and not cfg["output_only"],
                )
                require(
                    tuple(row[k] for k in ("step", "block", "server", "forward", "reset"))
                    == expected,
                    "step order",
                )
                steps[who].append(row)
            j += 1
    require(len(rows["release"]) == 2 * meta["output_vectors"], "number of releases")
    for who in range(2):
        rel = rows["release"][who::2]
        require(
            [(x["server"], x["number"]) for x in rel] == [(who, j + 1) for j in range(len(rel))],
            "release order",
        )
        check_time(sum(x["time_s"] for x in rel), rows["server"][who]["release_s"])
        for k in ("outer", "switches"):
            require(sum(x[k] for x in steps[who]) == meta[k], "step counters")
    # Only a block starting after a reset consumes bounded memory.
    idx = cfg["blocks"][0] if signed and len(cfg["blocks"]) > 1 else None
    return steps, idx


def trial(path, case, args, rep, original=False, archive=False):
    cmd = args.split()
    rows = parse(path.read_text())
    backend = one(rows, "backend")
    end = one(rows, "verified")
    require(backend["gomaxprocs"] == 1 and backend["shifts"] == "aes256ctr", "runtime")
    if archive:
        require(
            backend["go"] == "go1.24.4" and (original or backend["ifma"] == (case != "portable")),
            "build",
        )
    require(end["ok"] == 1 and end["modulus"] == 257, "output verification")
    if "ones" in end:
        require(0 <= end["ones"] <= end["slots"], "output tally")
    require([x["id"] for x in rows["server"]] == [0, 1], "server order")
    meta = {"case": case, "trial": rep}
    if "summary" in rows:
        summary = one(rows, "summary")
        for k in (
            "setup_s",
            "constants_s",
            "dealer_s",
            "client_s",
            "common_s",
            "audit_s",
            "peak_kib",
        ):
            meta[k] = summary[k]
        check_time(meta["setup_s"], meta["constants_s"] + meta["dealer_s"])
        c = one(rows, "cost")
        for k in (
            "switches",
            "dd",
            "ct_share",
            "outer",
            "public_components",
            "prep_scalings",
            "resets",
            "public_bytes",
        ):
            meta[k] = c[k]
        meta["unit_bytes"] = c["units_per_server_B"]
        if cmd[0] == "log":
            steps, index = reference(rows, meta)
        else:
            require(backend["audit"], "missing audit")
            steps, index = full(rows, cmd, meta)
        require(meta["slots"] == end["slots"], "output length")
    else:
        specialized = "assigned" in cmd
        tuned = specialized or "tuned" in cmd
        require(
            backend.get("tuned", False) == tuned and backend.get("assigned", False) == specialized,
            "tensor variant",
        )
        if original:
            records.parsed(path, cmd[0], "aes")
        steps, index = baseline(rows, cmd[0], tuned, meta, specialized)
    require(
        meta["ct_share"] == 2 * meta["dd"]
        and meta["dd"] == meta["switches"] + 2 * meta["base_products"],
        "DD accounting",
    )
    require(meta["setup_s"] > 0 and meta["client_s"] > 0 and meta["peak_kib"] > 0, "resources")
    n = meta["slots"]
    meta["input_B_slot"] = meta["input_bytes"] / n
    meta["fresh_B_slot"] = (meta["public_bytes"] + meta["unit_bytes"] + meta["input_bytes"]) / n
    meta["setup_us"] = meta["setup_s"] * 1e6 / n
    meta["client_us"] = meta["client_s"] * 1e6 / n
    for who, (server, items) in enumerate(zip(rows["server"], steps, strict=True)):
        values = {
            "eval": sum(x["eval_s"] for x in items),
            "prep": sum(x["prep_s"] for x in items),
            "common": meta["common_s"],
            "release": server["release_s"],
        }
        values["program"] = sum(values.values())
        if "summary" in rows:
            check_time(values["eval"], server["evaluation_s"])
            check_time(values["prep"], server["preparation_s"])
            if case == "again":
                values["prefix"] = (
                    sum(x["eval_s"] + x["prep_s"] for x in items[:2])
                    + rows["release"][who]["time_s"]
                )
        else:
            delta = server["total_s"] - server["audit_s"] - values["program"]
            require(-1e-6 < delta < 0.1, "baseline residual time")
        if index is not None:
            z = items[index]
            values["mul"] = z["eval_s"]
            values["mul_ready"] = z["eval_s"] + z["prep_s"]
            if who == 0:
                meta["mul_switches"] = z["switches"]
            require(z["switches"] == meta["mul_switches"], "server multiplication counts")
        for k, v in values.items():
            meta[f"{k}{who}_s"] = v
    for k in TIMERS:
        if k + "0_s" in meta:
            meta[k + "_s"] = (meta[k + "0_s"] + meta[k + "1_s"]) / 2
            meta[k + "_us"] = 1e6 * meta[k + "_s"] / n
    if "summary" in rows:
        check_time(meta["program_us"], summary["us_per_slot"], 1e-6)
    # Sum within a trial. Each server would do its own query work.
    meta["fresh_cpu_us"] = meta["setup_us"] + meta["client_us"] + 2 * meta["program_us"]
    return meta


def observations(directory, suites, archive=False):
    signature = (directory / "run.txt").read_text().splitlines()
    require(
        len(signature) == 4 and signature[-1] == "GOMAXPROCS=1 GOGC=30 GOMEMLIMIT=36GiB",
        "missing run metadata",
    )
    if archive:
        executable = ASSIGNED if suites == [assigned.SUITE] else RELEASE
        require(
            signature[:3]
            == ["sha256=" + executable, "core=4", "platform=Linux 7.0.0-1021-aws x86_64"],
            "release metadata",
        )
    lines = (directory / "order.tsv").read_text().splitlines()
    order = list(csv.reader(lines, delimiter="\t"))
    expected = [item for s in suites for item in measure.commands(s)]
    files = {x.stem for x in directory.glob("*.log")}
    require(not list(directory.glob("*.partial")), "unfinished trials")
    require(
        len(files) == len(order) == len(expected) and files == {x[0] for x in expected},
        "incomplete or unexpected sample",
    )
    rows = []
    previous = None
    for row, (label, case, cmd) in zip(order, expected, strict=True):
        path = directory / (label + ".log")
        require(
            row[:4] == [label, " ".join(cmd), str(int(case == "portable")), measure.sha256(path)],
            f"execution order or digest {label}",
        )
        start, end = map(datetime.fromisoformat, row[4:])
        require(
            (previous is None or previous <= start) and start < end, "overlap or clock reversal"
        )
        previous = end
        rows.append(trial(path, case, row[1], int(label[-2:]), archive=archive))
    return rows


def historical(directory):
    rows = []
    counts = defaultdict(int)
    lines = (directory / "order.tsv").read_text().splitlines()
    files = set()
    previous = None
    for label, start, args, binary_hash, raw_hash in csv.reader(lines, delimiter="\t"):
        require(previous is None or previous < start, "historical ordering")
        previous = start
        op, prg = args.split()
        require(op in OLD and prg == "aes" and binary_hash == PREVIOUS, "old binary")
        counts[op] += 1
        require(
            label
            == {"full": "before", "fused": "fused", "tensor": "tensor"}[op]
            + "-"
            + "abc"[counts[op] - 1],
            "old trial order",
        )
        path = directory / (label + ".log")
        require(measure.sha256(path) == raw_hash and start.endswith("Z"), "old observation")
        files.add(path)
        rows.append(trial(path, OLD[op], args, counts[op], original=True, archive=True))
    require(files == set(directory.glob("*.log")) and counts == {k: 3 for k in OLD}, "old sample")
    return rows


def summaries(rows):
    output = []
    groups = defaultdict(list)
    for x in rows:
        groups[x["case"]].append(x)
    for case, trials in groups.items():
        result = {"case": case, "trials": len(trials)}
        for k in META:
            result[k] = same([x.get(k) for x in trials])
        for field in [t + "_us" for t in TIMERS] + FIELDS:
            if field not in trials[0]:
                continue
            vals = [x[field] for x in trials]
            result[field] = median(vals)
            if field in ("program_us", "mul_us", "mul_ready_us", "setup_s", "client_s", "peak_kib"):
                result[field + "_min"], result[field + "_max"] = min(vals), max(vals)
        output.append(result)
    return output


def ratios(rows):
    """Each ratio uses the same timing boundary and equal trial index."""
    runs = defaultdict(list)
    for x in rows:
        runs[x["case"]].append(x)
    output = []
    for field, denominator in [
        ("mul_us", "restored"),
        ("program_us", "first"),
        ("program_us", "compact"),
        ("program_us", "restored"),
    ]:
        for other in ("c1a", "c1b", "c1pair", "c2", "load-a", "load-b", "load-pair"):
            if not runs[other] or not runs[denominator]:
                continue
            pairs = list(zip(runs[other], runs[denominator], strict=True))
            require(len(pairs) == 20 and all(a["trial"] == b["trial"] for a, b in pairs), "pairing")
            vals = sorted(a[field] / b[field] for a, b in pairs)
            ratio = median(a[field] for a, _ in pairs) / median(b[field] for _, b in pairs)
            if other in assigned.CASES:
                # The supplemental run was sequential, not interleaved.
                # Pairing its samples with the main suite would be arbitrary.
                output.append(
                    {
                        "metric": field,
                        "numerator": other,
                        "denominator": denominator,
                        "ratio_of_medians": ratio,
                    }
                )
                continue
            output.append(
                {
                    "metric": field,
                    "numerator": other,
                    "denominator": denominator,
                    "ratio_of_medians": ratio,
                    "paired_median": median(vals),
                    "paired_min": vals[0],
                    "paired_max": vals[-1],
                    "paired_rank6": vals[5],
                    "paired_rank15": vals[14],
                }
            )
    return output


def csv_text(rows):
    if not rows:
        return ""
    fields = list(dict.fromkeys(k for row in rows for k in row))
    output = StringIO()
    writer = csv.DictWriter(output, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({k: (f"{v:.9f}" if type(v) is float else v) for k, v in row.items()})
    return output.getvalue()


def check_manifest(root):
    src = records.hashes(root / "source.sha256")
    supplement = records.hashes(root / "extra.sha256")
    require(set(supplement) == {"assigned_test.go", "assigned.py"}, "supplementary sources")
    files = {p.name for ext in ("*.go", "*.s") for p in HERE.glob(ext)}
    files.update(["go.mod", "go.sum", "build.sh", "run.sh", "measure.py", "assigned.py"])
    require(files == set(src) | set(supplement) and not set(src) & set(supplement), "source set")
    for path, digest in {**src, **supplement}.items():
        require(measure.sha256(HERE / path) == digest, "source drift in " + path)
    # The uploaded primary driver had an extra blank line at EOF.
    on_host = records.hashes(root / "host.sha256")
    require(
        on_host
        == {
            "release": RELEASE,
            "assigned": ASSIGNED,
            "before": PREVIOUS,
            "measure.py": sha256((HERE / "measure.py").read_bytes() + b"\n").hexdigest(),
            "assigned.py": supplement["assigned.py"],
        },
        "host executable and driver hashes",
    )
    hardware = (root / "hardware.txt").read_text()
    require(
        all(
            x in hardware
            for x in (
                "m8azn.24xlarge",
                "AMD EPYC 9R05",
                "avx512ifma",
                "Ubuntu 24.04.5",
                "Logical processor 4",
                "GOMAXPROCS=1 GOGC=30 GOMEMLIMIT=36GiB",
            )
        ),
        "machine configuration",
    )
    build = (root / "build.txt").read_text()
    require(
        all(
            x in build
            for x in (
                "go1.24.4",
                "lattigo/v6",
                "v6.1.0",
                "CGO_ENABLED=0",
                "GOAMD64=v3",
                "-trimpath=true",
            )
        ),
        "build flags",
    )
    test = (root / "verify.txt").read_text()
    require(
        test.endswith("\nPASS\n") and "FAIL" not in test and "PASS: TestPrivateComparison" in test,
        "on-host verification",
    )
    manifest = {}
    for line in (root / "evidence.sha256").read_text().splitlines():
        digest, path = line.split("  ", 1)
        require(path not in manifest, "duplicate evidence digest")
        manifest[path] = digest
    require(
        set(manifest)
        == {
            "source.sha256",
            "extra.sha256",
            "host.sha256",
            "build.txt",
            "hardware.txt",
            "verify.txt",
            "observed/order.tsv",
            "observed/run.txt",
            "assigned/order.tsv",
            "assigned/run.txt",
            "previous/order.tsv",
        },
        "incomplete evidence manifest",
    )
    for path, digest in manifest.items():
        require(measure.sha256(root / path) == digest, "archive drift in " + path)

    def order(folder):
        with (root / folder / "order.tsv").open() as f:
            return list(csv.reader(f, delimiter="\t"))

    main, control, old = order("observed"), order("assigned"), order("previous")
    require(len(main) == 238 and len(control) == 100 and len(old) == 9, "suite sizes")
    require(old[-1][1] < main[0][-2] and main[-1][-1] <= control[0][-2], "suite ordering")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", type=Path, help="raw directory for a fresh measurement")
    ap.add_argument("--assigned", action="store_true", help="--run is a supplemental C1 run")
    ap.add_argument("--suites", nargs="+", choices=measure.SUITES, default=list(measure.SUITES))
    ap.add_argument("--write", action="store_true", help="regenerate the derived CSV files")
    a = ap.parse_args()
    archived = a.run is None
    if archived:
        check_manifest(ARCHIVE)
    assigned.register()
    if a.assigned and archived:
        ap.error("use --assigned with --run")
    suites = [assigned.SUITE] if a.assigned else a.suites
    rows = observations(ARCHIVE / "observed" if archived else a.run, suites, archived)
    if archived:
        rows += observations(ARCHIVE / "assigned", [assigned.SUITE], True)
        rows += historical(ARCHIVE / "previous")
    summary = summaries(rows)
    if archived:
        require(len(rows) == 347 and len(summary) == 36, "archive dimensions")
    for name, values in [("trials", rows), ("summary", summary), ("ratios", ratios(rows))]:
        if not values:
            continue
        content = csv_text(values)
        path = (ARCHIVE if archived else a.run) / (name + ".csv")
        if a.write:
            path.write_text(content)
        elif archived:
            require(path.read_text() == content, "stale derived file " + str(path))
    print(f"Verified {len(rows)} complete trials, {len(summary)} configurations")
    print("Per server in microseconds per occupied slot")
    print(f"{'Case':20} {'Runs':>4} {'Program':>11} {'Memory MUL':>12} {'Input B':>12}")
    for z in summary:
        mul = f"{z['mul_us']:.3f}" if "mul_us" in z else " "
        print(
            f"{z['case']:20} {z['trials']:4} {z['program_us']:11.3f} {mul:>12} {z['input_B_slot']:12.2f}"
        )


if __name__ == "__main__":
    main()
