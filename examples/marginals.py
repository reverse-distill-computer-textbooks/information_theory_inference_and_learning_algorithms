"""Forward–backward for a small HMM with stochastic rows and binary observations."""
from math import fsum, isfinite, log

STATES = range(2)


def infer(initial, transitions, emissions, observed):
    """Return log P(y) and smoothed rows P(X_t|y); None for impossible evidence."""
    # The fixed-size lab permits zeros but validates model and observation shapes.
    if len(transitions) != 2 or len(emissions) != 2:
        raise ValueError("the model must have two states")
    for row in (initial, *transitions, *emissions):
        if len(row) != 2 or any(not isfinite(x) or x < 0 for x in row) or abs(sum(row) - 1) > 1e-12:
            raise ValueError("rows must each specify a binary distribution")
    if any(not isinstance(y, int) or y not in (0, 1) for y in observed):
        raise ValueError("observations must be binary")
    if not observed:
        return 0.0, []
    forward, scales = [], []
    for t, y in enumerate(observed):
        prior = initial if t == 0 else [
            sum(forward[-1][i] * transitions[i][j] for i in STATES) for j in STATES
        ]
        raw = [prior[j] * emissions[j][y] for j in STATES]
        scale = sum(raw)
        if scale == 0:
            return None
        forward.append([a / scale for a in raw])
        scales.append(scale)

    smoothed = [None] * len(observed)
    backward = [1.0, 1.0]
    for t in range(len(observed) - 1, -1, -1):
        row = [a * b for a, b in zip(forward[t], backward)]
        smoothed[t] = [g / sum(row) for g in row]
        if t:
            y = observed[t]
            backward = [
                sum(transitions[i][j] * emissions[j][y] * backward[j] for j in STATES)
                for i in STATES
            ]
            # Only relative backward weights matter for smoothed marginals.
            backward = [beta / max(backward) for beta in backward]
    return fsum(log(s) for s in scales), smoothed


INITIAL = (0.6, 0.4)
TRANSITIONS = ((0.8, 0.2), (0.3, 0.7))
EMISSIONS = ((0.9, 0.1), (0.25, 0.75))

if __name__ == "__main__":
    log_evidence, rows = infer(INITIAL, TRANSITIONS, EMISSIONS, [0, 1, 1, 0])
    print(f"log P(y)={log_evidence:.6f}")
    print("P(X_t=1|y):", " ".join(f"{r[1]:.6f}" for r in rows))
