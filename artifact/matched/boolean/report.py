#!/usr/bin/env python3
"""Audit the Boolean repetitions, summarize per-trial server means and bind the paper."""

import argparse
import csv
from datetime import datetime
from decimal import Decimal as D
from hashlib import sha256
from io import StringIO
from pathlib import Path
import re
from statistics import median

from certificate import GATES, HERE, OUTPUT, certify, digits, prod, require
from record import charges, profiles, schedule

DATA = HERE/"aws-20261218"
PAPER = HERE.parents[2]/"paper"/"simd.tex"
ROUNDS = 20
START = "% BEGIN GENERATED boolean-values\n"
END = "% END GENERATED boolean-values"
# Public pairs and in-process checks are implied by the selected maps.
CHECKS = {"bks": (1,2), "interval": (7,9), "ca": (8,10), "cb": (11,13),
          "paired": (18,23), "tensor": (28,32), "crt": (1,2)}
POOLS = {"fixed": [(6,34,34),(10,31,31),(14,82,82)],
         "leveled": [(6,36,26),(10,33,20),(14,174,43)]}


def hashes(base, manifest, exact=None):
    items = {}
    for line in manifest.read_text().splitlines():
        sha, name = line.split("  ")
        require(name not in items and len(sha)==64, f"invalid checksum of {name}")
        path = (base/name).resolve()
        require(path.is_relative_to(HERE.parents[1]) and sha256(path.read_bytes()).hexdigest()==sha,
                f"checksum mismatch for {name}")
        items[name] = sha
    if exact is not None:
        require(set(items)==set(exact), "manifest contents")


def validate_archive():
    planned = list(schedule(ROUNDS))
    logs = {f"logs/{name}-{i:02}.log" for i,name,_ in planned}
    require(set(x.relative_to(DATA).as_posix() for x in (DATA/"logs").glob("*")) == logs, "trial set")
    hashes(DATA, DATA/"SHA256SUMS", logs|{"profiles.tsv","charges.txt","hardware.txt","build.txt",
                                          "overlay.sha256","order.csv"})
    for file in ("source","extra"):
        hashes(HERE.parent,HERE.parent/"aws-20261218"/(file+".sha256"))
    sources = [p.relative_to(HERE).as_posix() for p in (HERE/"_go").glob("*") if p.suffix in {".s",".go"}]
    hashes(HERE,DATA/"overlay.sha256",sources+["build.sh","integrate.py",
                                  "../aws-20261218/source.sha256","../aws-20261218/extra.sha256"])
    require((DATA/"profiles.tsv").read_bytes()==(HERE/"profiles.tsv").read_bytes(), "profile drift")
    require((DATA/"charges.txt").read_text()==charges(), "arithmetic certificate drift")
    hw = (DATA/"hardware.txt").read_text()
    build = (DATA/"build.txt").read_text()
    require(all(x in hw for x in ("Logical processor 4","AMD EPYC 9R05","avx512ifma","GOMAXPROCS=1")),
            "hardware")
    require(all(x in build for x in ("go1.24.4","GOAMD64=v3","lattigo/v6","v6.1.0")), "Go build")
    with (DATA/"order.csv").open() as f:
        order = list(csv.DictReader(f))
    end = None
    for row, (i,name,_) in zip(order,planned,strict=True):
        require((int(row["round"]),row["case"])==(i,name), "trial order")
        start,now = [datetime.fromisoformat(row[k]) for k in ("start_utc","end_utc")]
        require((end is None or end<=start) and start<now, "overlap or clock reversal")
        end = now
    return planned


def fields(line):
    return dict(x.split("=",1) for x in line.split() if "=" in x)


def row(lines, prefix, **wanted):
    found = [fields(line) for line in lines if line.startswith(prefix)]
    match = [r for r in found if all(r.get(k)==str(v) for k,v in wanted.items())]
    require(len(match)==1, f"expected exactly one {prefix}{wanted}")
    return match[0]


def has(r, **expect):
    for k,v in expect.items():
        require(str(v)==r.get(k),f"expected {k}={v} in {r}")


def elapsed(r, key):
    t = D(r[key])
    require(t.is_finite() and t > 0, f"invalid time {key}")
    return t


def trial(name, i, cmd, text):
    b = certify(cmd)
    n, slots, L = b.n,b.slots,len(b.Q)
    lines = text.splitlines()
    has(row(lines,"binary "),name=cmd.split()[0],go="go1.24.4",gomaxprocs=1,
        shifts="aes256ctr",ifma="true",distribution="uniform-bits")
    require(lines[-1].startswith("verified ") and lines[-1].endswith(" ok=1"),"incomplete audit")
    audit = row(lines,"verified ")
    has(audit,modulus=OUTPUT,ok=1)
    full = bool(b.T)
    steps = full or name=="crt"
    sizes = row(lines, "profile " if full else "config ")
    has(sizes,n=n,p=prod(b.P).bit_length(),q=prod(b.Q).bit_length())
    if full:
        has(sizes,t=prod(b.T).bit_length(),f=2,m=2,fw=42,rw=42,schedule=2,branches=1)
        for index,(baby,giant) in enumerate(b.maps):
            has(row(lines,"map ",index=index),baby=baby,giant=giant)
        for index,(a,c) in enumerate([(3,6),(5,10)]):
            has(row(lines,"stage ",index=index),p=prod(b.P[:a]).bit_length(),
                q=prod(b.Q[:c]).bit_length(),plimbs=a,qlimbs=c)
    else:
        has(sizes,slots=slots,limbs=L)
        if name in ("ca","cb","paired","tensor"):
            has(row(lines,"layout "),index=2 if name=="tensor" else 4)
    for label, expected in (("t", b.T),("p",b.P),("q",b.Q)):
        if not expected:
            continue
        matches = re.findall(r"(?:^|\s)"+label+r"(?:= \[([0-9 ]+)\]| ([0-9 ]+)$)",text, re.M)
        require(len(matches)==1 and tuple(map(int, "".join(matches[0]).split()))==expected, "prime list "+label)

    if full:
        pools = POOLS[name]
        for limbs,bodies,bases in pools:
            has(row(lines,"pool ",limbs=limbs),bodies=bodies,bases=bases)
        public = sum(l*(x+y)*8*n for l,x,y in pools)
        unit, inputs = 16*n*3, 64*n*L
        has(row(lines,"material "),inputs_B=inputs,public_pairs=sum(x for _,x,_ in pools),levels=2)
        cost = row(lines,"cost ")
        has(cost,dd=b.dd,switches=b.dd-4,ct_share=2*b.dd,outer=sum(c[2] for c in b.calls),
            public_components=sum(c[3] for c in b.calls),resets=2,prep_scalings=0,refresh=0,
            inner=175 if name=="fixed" else 182,public_bytes=public,units_per_server_B=unit)
        has(audit,slots=slots,internal_tags=134,boundaries=2)
        info = row(lines,"summary ")
        setup, client = elapsed(info,"setup_s"), elapsed(info,"client_s")
        require(setup==elapsed(info,"constants_s")+elapsed(info,"dealer_s"),"setup decomposition")
        peak = int(info["peak_kib"])
    else:
        k,checks = CHECKS[name]
        per_input = 4 if name=="paired" else 2
        info = row(lines,"SETUP ")
        has(info,public_pairs=k,pairs_per_input=per_input)
        public, unit, inputs = 16*n*L*k, 16*n*L, 32*n*L*per_input
        setup = elapsed(info,"constants_s")+elapsed(info,"keygen_s")
        client = elapsed(info,"encrypt_all_s" if steps else "encrypt_two_s")
        if steps:
            has(audit,slots=slots,internal_tags=checks,boundaries=2)
            peak = int(row(lines,"memory ")["peak_kib"])
        else:
            has(audit,tag_checks=checks,coefficients=n*(4 if name=="paired" else 2),slot_checks=slots)
            peak = int(audit["peak_kib"])
    if steps:
        require(0<=int(audit["ones"])<=slots,"output weight")
    require(peak>0,"resident memory")
    phases = []
    require(sum(x.startswith("step=" if steps else "instruction ") for x in lines)==4,"timing count")
    for j in [0,1]:
        server = row(lines,"server ",id=j)
        release = elapsed(server,"release_s")
        times = []
        for t in [0,1]:
            if steps:
                r = row(lines,"step=",server=j,step=t+1)
                dd,aut,outer,matrix = b.calls[t]
                has(r,dd=dd,switches=aut,outer=outer,public_components=matrix,
                    forward=str(full and t==1).lower(), reset=str(full).lower())
            else:
                r = row(lines,"instruction ",server=j,id=t)
                load = 4 if name=="paired" else 2
                dd = b.dd-load if t else load
                matrix = (202 if name=="tensor" else 4 if name=="paired" else 2 if name in ("ca","cb") else 0)
                has(r,dd=dd,switches=dd-load,ct_share=2*dd,refresh=dd,outer=dd,prep_scalings=0,
                    public_components=t*matrix,inner=0,resets=0)
                require(D(r["prep_s"])==0,"server preparation")
            times.append(elapsed(r,"eval_s"))
        if steps:
            require(sum(times)==elapsed(server,"evaluation_s") and
                    release==elapsed(row(lines,"release ",server=j,number=1),"time_s"),"time reconstruction")
        else:
            require(sum(times)+release+elapsed(server,"audit_s")<=elapsed(server,"total_s"),"server CPU")
        phases.append([*times,release])
    load, mul, release = [sum(ts)/2 for ts in zip(*phases)]
    program = load+mul+release
    if full:
        require(abs(D(info["us_per_slot"])-program*10**6/slots)<=D("0.0000005"),"program rounding")
    score = D(10**6)/slots
    return dict(case=name,trial=i,n=n,slots=slots,p_bits=prod(b.P).bit_length(),q_bits=prod(b.Q).bit_length(),
                arithmetic_bits=digits(b.ideal_ctr*GATES),mul_dd=dd,mul_switches=int(r["switches"]),
                mul_public_components=int(r["public_components"]),public_B=public,unit_B=unit,inputs_B=inputs,
                bytes_slot=D(public+unit+inputs)/slots,setup_s=setup,encrypt_s=client,peak_kib=peak,
                load_us=load*score,server0_mul_s=phases[0][1],server1_mul_s=phases[1][1],mul_ms=mul*1000,
                mul_us=mul*score,release_us=release*score,program_us=program*score,
                all_roles_us=(2*program+client+setup)*score)


def aggregate(rows):
    out = []
    for case in profiles():
        selected = [r for r in rows if r["case"]==case]
        require(len(selected)==ROUNDS, "number of trials")
        summary = dict(case=case, rounds=ROUNDS)
        for col in list(selected[0])[2:]:
            values = [r[col] for r in selected]
            if isinstance(values[0], D) or col=="peak_kib":
                summary[col] = median([D(v) for v in values])
            else:
                require(len(set(values))==1,"parameter drift "+col)
                summary[col] = values[0]
            if col=="mul_us":
                ordered = sorted(values)
                summary.update(min_us=ordered[0],lo_us=ordered[5],hi_us=ordered[14],max_us=ordered[-1])
        out.append(summary)
    return out


def ratios(rows, summary):
    out = []
    ix = {r["case"]:r for r in summary}
    timings = {(r["case"],r["trial"]):r["mul_us"] for r in rows}
    for num,den in [("bks","interval"),("interval","bks"),
                    *((case, scheme) for scheme in ("fixed","leveled")
                      for case in ("bks","interval","ca","cb","paired","tensor")),
                    ("fixed","crt"),("leveled","crt"),("leveled","fixed")]:
        by_round = sorted(timings[num,i]/timings[den,i] for i in range(1,ROUNDS+1))
        out.append(dict(numerator=num,denominator=den,ratio=ix[num]["mul_us"]/ix[den]["mul_us"],
                        paired_median=median(by_round),lo=by_round[5],hi=by_round[14],
                        paired_min=by_round[0],paired_max=by_round[-1]))
    return out


def csv_file(records):
    io = StringIO()
    w = csv.DictWriter(io,fieldnames=list(records[0]),lineterminator="\n")
    w.writeheader()
    for r in records:
        w.writerow({k:f"{v:.9f}" if isinstance(v,D) else v for k,v in r.items()})
    return io.getvalue()


def manuscript(source, summary, rel):
    require(source.count(START)==source.count(END)==1,"Boolean markers")
    pre,tail = source.split(START)
    _,body = tail.split(END)
    keys = set(re.findall(r"\\boolbench\{([^}]+)\}",body))
    require(bool(keys),"missing Boolean references")
    obs = {}
    for r in summary:
        name = r["case"]
        for field in ("mul_us","load_us","release_us","program_us","min_us","max_us","lo_us","hi_us",
                      "mul_ms","setup_s","encrypt_s","all_roles_us"):
            x = r[field]
            places = 4 if x<1 else 3 if x<10 else 2
            obs[name+"/"+field] = f"{x:,.{places}f}".replace(",","{,}")
        for field in ("mul_switches","mul_dd","arithmetic_bits","n","slots","p_bits","q_bits"):
            obs[name+"/"+field] = str(r[field])
        for key, field, divisor in (("pub","public_B",10**6),("input","inputs_B",10**6),
                                     ("memory","peak_kib",1024**2)):
            obs[name+"/"+key] = f"{D(r[field])/divisor:,.2f}".replace(",","{,}")
        obs[name+"/inputSlot"] = f"{D(r['inputs_B'])/r['slots']:,.0f}".replace(",","{,}")
    for pair in rel:
        obs[pair["numerator"]+"/"+pair["denominator"]] = f"{pair['ratio']:.2f}"
    index = {r["case"]:r for r in summary}
    for name in ("fixed","leveled"):
        # First width where serial Interval batches would exceed the
        # median time of one full batch. This is a projection.
        k = int(index[name]["mul_ms"] // index["interval"]["mul_ms"])
        obs[name+"/cross"] = f"{k*index['interval']['slots']+1:,}".replace(",","{,}")
        obs[name+"/batches"] = str(k+1)
    require(keys<=obs.keys(), "Missing measurements "+str(sorted(keys-obs.keys())))
    values="\n".join(r"\datum{boolean/"+k+"}{"+obs[k]+"}" for k in sorted(keys))
    return pre+START+values+"\n"+END+body


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write",action="store_true",help="refresh tables and embedded TeX values")
    ap.add_argument("--data-only",action="store_true",help="check logs and CSVs without the paper")
    args = ap.parse_args()
    rows = [trial(name,i,cmd,(DATA/"logs"/f"{name}-{i:02}.log").read_text())
            for i,name,cmd in validate_archive()]
    summary = aggregate(rows)
    rel = ratios(rows,summary)
    targets = [(HERE/"trials.csv",csv_file(rows)),(HERE/"summary.csv",csv_file(summary)),
               (HERE/"ratios.csv",csv_file(rel))]
    if not args.data_only:
        targets.append((PAPER,manuscript(PAPER.read_text(),summary,rel)))
    for path, new in targets:
        if args.write:
            path.write_text(new)
        else:
            require(path.read_text()==new,"stale publication file "+str(path))
    for r in summary:
        print("{:8s}  {:10.4f} us/slot  {:9.3f} ms/batch  {} bits".format(
            r["case"], r["mul_us"], r["mul_ms"], r["arithmetic_bits"]))
    print(f"Verified {len(rows)} trials and the full {GATES:,}-operation arithmetic budgets.")


if __name__ == "__main__":
    main()
