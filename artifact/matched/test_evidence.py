"""Regression and rejection tests for the self-contained experiment archive."""

import csv
import re
import tempfile
import unittest
from decimal import Decimal
from pathlib import Path
from statistics import median

import report as audit

ROOT = audit.ARCHIVE


def table(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def field(line, key):
    return Decimal(re.search(rf"(?:^| ){key}=([0-9.]+)(?: |$)", line)[1])


class Evidence(unittest.TestCase):
    def setUp(self):
        self.summary = {r["case"]: r for r in table(ROOT / "summary.csv")}

    def test_medians_from_clocks(self):
        # Compute medians directly from printed durations, using decimal
        # arithmetic. Avoid the trial parser and its aggregation helpers.
        for name, index in (
            ("restored", 2),
            ("again", 3),
            ("c1a", 1),
            ("c1b", 1),
            ("c2", 1),
            ("load-a", 1),
            ("load-b", 1),
        ):
            row = self.summary[name]
            directory = "assigned" if name.startswith("load-") else "observed"
            own = name in ("restored", "again")
            values = []
            times = []
            for path in (ROOT / directory).glob(name + "-[0-9][0-9].log"):
                lines = path.read_text().splitlines()
                ops = [s for s in lines if s.startswith("step=" if own else "instruction ")]
                chosen = [s for s in ops if field(s, "step" if own else "id") == index]
                self.assertEqual(len(chosen), 2)
                self.assertEqual({field(s, "server") for s in chosen}, {0, 1})
                seconds = sum(field(s, "eval_s") for s in chosen)
                values.append(seconds * 500000 / int(row["slots"]))
                total = sum(field(s, "eval_s") + field(s, "prep_s") for s in ops)
                total += sum(field(s, "release_s") for s in lines if s.startswith("server "))
                times.append(total * 500000 / int(row["slots"]))
            self.assertEqual(len(values), int(row["trials"]))
            for key, vals in (("mul_us", values), ("program_us", times)):
                self.assertLess(abs(median(vals) - Decimal(row[key])), Decimal("0.000000001"))

    def test_displayed_primary_rows(self):
        # The README contains inline figures. Catch stale numbers there too.
        readme = (ROOT.parent / "README.md").read_text().split("## Earlier measurements")[0]
        rows = [r for r in readme.splitlines() if r.startswith("| ")][1:]
        cases = ["restored", "first", "compact", "c1a", "c1b", "c1pair", "c2", "load-a", "load-b"]
        self.assertEqual(len(rows), len(cases))
        for text, name in zip(rows, cases, strict=True):
            r = self.summary[name]
            numbers = [v.strip() for v in text.strip("|").split("|")][1:]
            self.assertEqual(
                numbers,
                [
                    f"{int(r['slots']):,}",
                    f"{Decimal(r['mul_us']):,.2f}" if r["mul_us"] else "—",
                    f"{Decimal(r['program_us']):,.2f}",
                    f"{Decimal(r['input_B_slot']):,.0f}",
                ],
            )

    def test_incompatible_ratios_excluded(self):
        ratios = table(ROOT / "ratios.csv")
        self.assertEqual(len(ratios), 28)
        for r in ratios:
            self.assertNotIn("release", (r["numerator"], r["denominator"]))
            self.assertEqual(r["paired_median"] == "", r["numerator"].startswith("load-"))
            a = Decimal(self.summary[r["numerator"]][r["metric"]])
            b = Decimal(self.summary[r["denominator"]][r["metric"]])
            self.assertLess(abs(a / b - Decimal(r["ratio_of_medians"])), Decimal("0.000000001"))

    def test_full_batch_accounting(self):
        trials = table(ROOT / "trials.csv")
        for name, row in self.summary.items():
            slots = int(row["slots"])
            size = sum(int(row[k]) for k in ("input_bytes", "public_bytes", "unit_bytes"))
            self.assertLess(
                abs(Decimal(size) / slots - Decimal(row["fresh_B_slot"])), Decimal("1e-9")
            )
            costs = []
            for r in trials:
                if r["case"] != name:
                    continue
                keys = ("setup_s", "client_s", "program0_s", "program1_s")
                costs.append(sum(Decimal(r[k]) for k in keys) * 1000000 / slots)
            self.assertEqual(len(costs), int(row["trials"]))
            self.assertLess(abs(median(costs) - Decimal(row["fresh_cpu_us"])), Decimal("1e-8"))

    def test_mutated_log_rejected_without_digest(self):
        original = (ROOT / "observed" / "again-01.log").read_text()
        args = next(" ".join(v) for k, c, v in audit.measure.commands("controls") if c == "again")
        changes = [
            ("ok=1", "ok=0"),
            ("slots=65536", "slots=65535"),
            ("reset=true", "reset=false"),
            ("certified_bits=182", "certified_bits=183"),
            ("input_bytes_per_slot=2784", "input_bytes_per_slot=1856"),
            ("q_bits=1740", "q_bits=1680"),
            ("switches=290", "switches=289"),
            ("release number=2 server=0", "release number=1 server=0"),
            ("server id=1", "server id=0"),
            ("modulus=257", "modulus=256"),
            ("ifma=true", "ifma=false"),
            ("us_per_slot=", "us_per_slot=1"),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            test = Path(tmp) / "trial.log"
            for before, after in changes:
                with self.subTest(field=before):
                    self.assertIn(before, original)
                    test.write_text(original.replace(before, after, 1))
                    with self.assertRaises(ValueError):
                        audit.trial(test, "again", args, 1, archive=True)


if __name__ == "__main__":
    unittest.main()
