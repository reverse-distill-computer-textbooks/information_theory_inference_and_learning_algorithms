from itertools import product
from unittest import TestCase

from examples.fountain import recover, repair


class Fountain(TestCase):
    def test_all_three_symbol_mask_sets_and_binary_sources(self):
        sources = list(product(range(2), repeat=3))
        for subset in range(128):
            masks = [m for m in range(1, 8) if subset & (1 << (m - 1))]
            for src in sources:
                packets = [(m, repair(src, m)) for m in masks]
                matches = [u for u in sources if all(
                    sum(u[j] for j in range(3) if m & (1 << j)) % 2 == b
                    for m, b in packets
                )]
                expected = ("recovered", list(src)) if len(matches) == 1 else ("need more", None)
                self.assertEqual(recover(3, packets), expected)

    def test_full_rank_without_singletons_and_conflicts(self):
        src = [0x42, 0x91, 0x2f]
        packets = [(m, repair(src, m)) for m in (3, 5, 7)]
        m, b = packets[0]
        self.assertEqual(recover(3, packets + [(m, b)]), ("recovered", src))
        self.assertEqual(recover(3, packets + [(m, b ^ 128)]), ("inconsistent", None))
        with self.assertRaises(ValueError):
            recover(3, [(8, 1)])
