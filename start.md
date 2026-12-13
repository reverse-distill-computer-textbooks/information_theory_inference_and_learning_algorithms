# Information Theory, Inference, and Learning Algorithms

A decoder, a compressor, and a statistical learner ask different questions of a probability model. A compressor assigns short representations to likely messages. A decoder asks which latent message could have produced the received output. A learner asks which hypotheses still explain the observations and how much uncertainty remains. Learning to switch between these questions without confusing their objectives is the point of this guide.

## Reading map

- **1–11:** Connect expected description length to entropy and separate the best asymptotic noisy-channel rate from performance on a finite block.
- **12–19:** Work through coding and constrained sequences, then compare algebraic structure with message passing and probability updates.
- **20–37:** Start with enumeration as an oracle. Exploit local factorization for exact sums; use approximation when the intermediate factors grow too large.
- **38–46:** Compare a training objective, a class of functions, and a probabilistic account of uncertainty. They are different parts of a model.
- **47–50:** See how a sparse structure changes the cost of decoding. “Few constraints per symbol” does not mean “any received subset is sufficient.”

Each chapter teaches its material on its own: definitions, derivations, worked examples, exam traps, a cheat sheet and practice problems with full solutions. The examples and checkpoints are original and keyed to the 2003 first printing; they do not reproduce or solve the author’s exercises. Prefer a small analytic test before trusting a numeric implementation. The two labs use the same pattern: write an oracle for a tiny case, then run the better-scaling algorithm on it.

## Lab: exact marginals

![A chain of three hidden states with a distinct observation beneath each. Forward and backward messages pass in opposite directions.](assets/trellis.svg)

In a two-state hidden Markov model, each state depends only on its predecessor, and an observation depends only on the state at its own time. Multiplying along one path gives one joint probability, not a posterior marginal. To sum over all paths, collect the weight of the prefix in a forward message and the weight of the future observations conditioned on the current state in a backward message. Their product at each state, divided by the sum over states, gives the smoothed posterior. For fixed state count K, the naive S-step path list grows as K^S; forward–backward uses O(SK²) work.

The forward pass renormalizes each row and records the normalizer sₜ = P(yₜ|y₁…yₜ₋₁). The sum of ln sₜ is the log evidence. The backward vector also rescales after each transition; the common scale disappears when forming posterior ratios. If a forward normalizer is zero in the toy model, evidence is impossible; do not return a normalized posterior. Scaling prevents underflow from repeatedly multiplying ordinary probabilities, but is not a claim about extremely small individual floating-point inputs.

In the demo, initial probabilities are (0.6, 0.4), each state tends to persist, and symbol 1 is more likely under state 1. Given observations (0,1,1,0), the smoothed probabilities of state 1 are about (0.344832, 0.852503, 0.852503, 0.344832). Earlier and later observations both matter. Exhaustive enumeration checks those same formulas on every binary observation of length 0–6 under three models, including impossible evidence.

- [Python implementation](examples/marginals.py) and [Python tests](tests/test_marginals.py)
- [Rust implementation and tests](examples/marginals.rs)

**Check:** Would replacing every sum by a max still produce the marginal? No. Summation counts evidence across all compatible paths. Maximization selects the best path and solves a different problem.

## Lab: XOR repair packets

Each packet explicitly says which source bytes it XORs. A receiver treats the mask as a binary coefficient row and its byte value as eight simultaneous right-hand sides. An independent row adds a pivot; a dependent row provides no new rank. A zero coefficient row with nonzero payload signals conflicting equations. Zero rows with zero payload are harmless duplicates.

Use source bytes (42, 91, 2f) in hexadecimal and receive masks 011, 101, 111. Each row initially has degree at least two, so a pure degree-one peeling decoder has no first move. The three rows nevertheless have full rank; XOR row operations reveal each byte. Receiving just the first two does not uniquely determine the source. The elimination lab is a small demonstration of rank, not an implementation of an interoperable fountain code; it has no packet format, degree distribution, or channel integrity protection.

- [Python implementation](examples/fountain.py) and [Python tests](tests/test_fountain.py)
- [Rust implementation and tests](examples/fountain.rs)

**Check:** Will every corrupt payload be detected? No. If independent rows already fix a unique solution, altered payloads can produce a different solution with no contradiction. Reliable packet integrity is outside this erasure-model lab.

[Run instructions and edition references](README.md)
