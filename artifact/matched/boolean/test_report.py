#!/usr/bin/env python3
"""Check the published medians independently and exercise rejected records."""

import csv
from fractions import Fraction
import re
from statistics import median
import unittest

from report import DATA, HERE, trial
from record import profiles
from certificate import GATES, certify


class BooleanEvidence(unittest.TestCase):
    def test_raw_clocks(self):
        # Use integer nanoseconds from the two server lines. In particular,
        # taking the two server medians separately would give a different result.
        clock = re.compile(r"^(?:step=2 server=[01]|instruction server=[01] id=1) "
                           r".* eval_s=(\d+\.\d{9})$", re.M)
        with (HERE / "summary.csv").open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual([r["case"] for r in rows], list(profiles()))
        for row in rows:
            name = row["case"]
            totals = []
            for index in range(1, 21):
                log = DATA / "logs" / f"{name}-{index:02}.log"
                clocks = clock.findall(log.read_text())
                self.assertEqual(len(clocks), 2, log)
                totals.append(sum(int(c.replace(".", "")) for c in clocks))
            duration = median(Fraction(n, 2) for n in totals)
            for column, factor in [("mul_us", 1000 * int(row["slots"])), ("mul_ms", 10**6)]:
                difference = abs(duration / factor - Fraction(row[column]))
                self.assertLessEqual(difference, Fraction(1, 2 * 10**9), name)

    def test_changed_record(self):
        for name, old, new in [
                ("fixed", "index=1 p=300", "index=1 p=301"),
                ("leveled", "reset=true", "reset=false"),
                ("interval", "id=1 dd=8", "id=1 dd=7"),
                ("tensor", "index=2", "index=1"),
                ("bks", "ok=1", "ok=0"),
                ("crt", "1179649", "1179650")]:
            with self.subTest(case=name, token=old):
                text = (DATA / "logs" / f"{name}-01.log").read_text()
                self.assertIn(old, text)
                with self.assertRaises(ValueError):
                    trial(name, 1, profiles()[name], text.replace(old, new, 1))

    def test_budget(self):
        self.assertEqual(GATES, 2**20)
        for args in profiles().values():
            self.assertLessEqual(certify(args).ideal_ctr * GATES, Fraction(1, 2**40), args)
        # Doubling the Interval width at unchanged modulus fails this bound.
        self.assertGreater(certify("interval-64").ideal_ctr * GATES, Fraction(1, 2**40))
        self.assertLessEqual(certify("interval-64-wide").ideal_ctr * GATES, Fraction(1, 2**40))


if __name__ == "__main__":
    unittest.main()
