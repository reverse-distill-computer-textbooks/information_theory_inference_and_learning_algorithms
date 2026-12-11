from itertools import product
from math import exp, isfinite, log
from unittest import TestCase

from examples.marginals import EMISSIONS, INITIAL, TRANSITIONS, infer


def oracle(p, a, b, observed):
    if not observed:
        return 0.0, []
    evidence = 0
    marginals = [[0, 0] for _ in observed]
    for states in product(range(2), repeat=len(observed)):
        weight = p[states[0]] * b[states[0]][observed[0]]
        for t in range(1, len(states)):
            weight *= a[states[t - 1]][states[t]] * b[states[t]][observed[t]]
        evidence += weight
        for t, x in enumerate(states):
            marginals[t][x] += weight
    if not evidence:
        return None
    return log(evidence), [[v / evidence for v in row] for row in marginals]


class Marginals(TestCase):
    def test_all_short_observations_against_enumeration(self):
        models = [
            (INITIAL, TRANSITIONS, EMISSIONS),
            ((1.0, 0.0), ((1.0, 0.0), (0.0, 1.0)), ((1.0, 0.0), (0.0, 1.0))),
            ((0.5, 0.5), ((0.0, 1.0), (1.0, 0.0)), EMISSIONS),
        ]
        for model in models:
            for n in range(7):
                for observed in product(range(2), repeat=n):
                    ref = oracle(*model, observed)
                    actual = infer(*model, observed)
                    if ref is None:
                        self.assertIsNone(actual)
                        continue
                    log_evidence, marginals = actual
                    self.assertAlmostEqual(log_evidence, ref[0], 12)
                    self.assertEqual(len(marginals), len(ref[1]))
                    for row, expected in zip(marginals, ref[1]):
                        for got, want in zip(row, expected):
                            self.assertAlmostEqual(got, want, 12)

    def test_underflow_resistance_and_validation(self):
        l, rows = infer(INITIAL, TRANSITIONS, EMISSIONS, [1] * 4000)
        self.assertTrue(isfinite(l) and exp(l) == 0.0)
        self.assertTrue(all(abs(sum(row) - 1) < 1e-12 for row in rows))
        with self.assertRaises(ValueError):
            infer(INITIAL, TRANSITIONS, EMISSIONS, [2])
