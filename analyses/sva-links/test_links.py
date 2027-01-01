"""Negative controls for the two lane orders, source sites and displayed differences."""
import json
import unittest
import run


class CheckLinks(unittest.TestCase):
    def setUp(self):
        self.keys, self.partners, _ = run.expected_sites()
        self.rows = list(run.read(run.HERE / "input/observed.tsv"))

    def alter(self, arm, **changes):
        # Offset 885 has a true partner at 925 on B, but B's own 885 is unpaired.
        row, = [r for r in self.rows if r["order"] == "BA" and r["source"] == arm
                and r["offset0"] == "885"]
        row.update(changes)
        run.check_observed(self.rows, self.keys, self.partners)

    def test_equal_offset_mispair(self):
        with self.assertRaisesRegex(ValueError, "Wrong partner"):
            self.alter("A", observed_partner_offset0="885", partner_key=self.keys["B"][885])

    def test_missed_link(self):
        with self.assertRaisesRegex(ValueError, "Withheld"):
            self.alter("A", observed_partner_offset0="", partner_key="", partner_context="")

    def test_false_link(self):
        with self.assertRaisesRegex(ValueError, "False link"):
            self.alter("B", observed_partner_offset0="885", partner_key=self.keys["A"][885],
                       partner_context="native")

    def test_wrong_order(self):
        with self.assertRaisesRegex(ValueError, "repeated source"):
            self.alter("B", order="AB")

    def test_missing_site(self):
        with self.assertRaisesRegex(ValueError, "Missing 1 sources"):
            run.check_observed(self.rows[:-1], self.keys, self.partners)

    def test_wrong_count(self):
        with self.assertRaisesRegex(ValueError, "count mismatch"):
            self.alter("A", count="2393")

    def test_altered_measurement(self):
        profiles = run.load_profiles(self.keys)
        first = next(iter(profiles["A"].values()))
        first["values"][885] += 0.1  # Correct links alone cannot establish score agreement.
        recorded = json.loads((run.HERE / "input/run.json").read_text())
        with self.assertRaisesRegex(ValueError, "digest mismatch"):
            run.check_readouts(profiles, self.keys, self.partners, recorded)


if __name__ == "__main__":
    unittest.main()
