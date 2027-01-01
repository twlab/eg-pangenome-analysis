"""Small examples with explicit CpG offsets for the Table 12 rules."""
from fractions import Fraction
from unittest import TestCase, main
from sensitivity import classify


class PlacementTests(TestCase):
    def test_any_pair_can_change_with_no_swap(self):
        # The terminal cytosine is inside the graph but its G enters only at +1.
        flags, minimum = classify({4: 4, 9: 8}, 10, 0, 1)
        self.assertEqual(minimum, 1)
        self.assertTrue(flags["all"]["any_ge1"])
        self.assertFalse(flags["all"]["swap"])
        self.assertFalse(flags["all"]["equal_ge1"])

    def test_equal_count_can_exclude_the_graph(self):
        # Both alternatives contain two sites, while the graph contains three.
        flags, _ = classify({0: 0, 6: 5, 10: 10}, 12, -2, 2)
        self.assertTrue(flags["all"]["equal_ge5"])
        self.assertFalse(flags["all"]["anchored_swap"])
        self.assertFalse(flags["all"]["anchored_ge1"])

    def test_zero_is_measured_and_threshold_is_inclusive(self):
        for delta in (1, 5):
            for step in (Fraction(0), -Fraction(1, 10**16)):
                flags, _ = classify({0: 0, 4: 4, 10: 2 * delta + step}, 10, 0, 2)
                self.assertTrue(flags["all"]["complete"])
                self.assertEqual(flags["all"][f"anchored_ge{delta}"], step == 0)

    def test_match_denominator_over_full_union(self):
        # The terminal CpG enters only at +9.
        flags, _ = classify({0: 0, 10: 0, 19: None}, 12, 0, 9)
        self.assertFalse(flags["within_8"]["complete"])
        self.assertNotIn("any_ge1", flags["within_8"])
        self.assertTrue(flags["all"]["swap"])
        self.assertFalse(flags["within_8"]["swap"])

    def test_inclusion_of_eight_and_exclusion_of_nine(self):
        for k in (8, 9):
            flags, _ = classify({0: 0, 10: 0, 10 + k: 50}, 12, 0, 9)
            self.assertTrue(flags["all"]["anchored_ge5"])
            self.assertEqual(flags["within_8"]["anchored_ge5"], k == 8)

    def test_repeated_membership_is_not_a_swap(self):
        flags, _ = classify({2: 4}, 10, -2, 2)
        self.assertTrue(flags["all"]["complete"])
        self.assertFalse(flags["all"]["membership"])
        self.assertFalse(flags["all"]["swap"])
        self.assertFalse(flags["all"]["any_ge1"])


if __name__ == "__main__":
    main()
