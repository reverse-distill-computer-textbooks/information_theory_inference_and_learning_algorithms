# Appendix A · Reading the notation

## Learning goals

- Read probability expressions such as P(x | y, ℋ), P(x, y) and P(D | w) correctly: which symbols are random, which are fixed, and what is normalised.
- Tell probabilities from probability densities, and apply the sum rule, product rule and Bayes' theorem in this notation.
- Read vectors, matrices, sequences xᴺ, alphabets 𝒜_X and index ranges without confusing superscripts with powers.
- Convert between bits, nats and bans (and decibels), and use H₂(p), log-odds and log-likelihood ratios with the right base.
- Recognise the remaining symbols used across the notes (≃, ∝, ⟨·⟩, Normal(·), δ, O(·), argmax) and use them precisely.

## Distinguish a variable, a value, and a distribution

Let X denote a random variable and x denote one of its values. The expression p(x) gives the probability assigned to that outcome, not the outcome itself. In a probability table, check what each entry conditions on before comparing rows. If a fair die has event A = “even” and event B = “at least four,” then P(A|B) = 2/3 because B leaves {4,5,6}; P(B|A) = 2/3 in this example as well, but the two denominators refer to different events. Change B to “at least five” and the values become 1/2 and 1/3. Label rows and normalize over the variable that is free.

### Ensembles and the shorthand P(x)

An **ensemble** X is a triple (x, 𝒜_X, 𝒫_X): the outcome x is a random variable taking values in the **alphabet** 𝒜_X = {a₁, …, a_I} with probabilities 𝒫_X = {p₁, …, p_I}, pᵢ ≥ 0, ∑ pᵢ = 1. The book and these notes usually write P(x) as shorthand for P(x = aᵢ), and P(x) on its own may also mean the whole function (the distribution). Context decides; when in doubt, write P(x = a) for a number and P(·) or "the distribution of x" for the function. The book generally uses lower-case letters for random variables as well as their values; the upper-case X of the paragraph above names the ensemble.

### Commas, bars and the conditioning hypothesis

```text
P(x, y)          joint probability of x AND y
P(x | y)         conditional: probability of x given that y is known; a function of x for each fixed y
P(x | y, ℋ)      the same, also conditioned on the modelling assumptions ℋ (the "hypothesis space")
P(D | w, ℋ)      likelihood: probability of data D given parameters w, read as a function of w
∑_x P(x | y) = 1        normalised over the variable to the LEFT of the bar
∑_y P(x | y) ≠ 1  in general
```

The **sum rule** (marginalisation) and **product rule** are

```text
P(x | ℋ) = ∑_y P(x, y | ℋ)
P(x, y | ℋ) = P(x | y, ℋ) P(y | ℋ) = P(y | x, ℋ) P(x | ℋ)
⇒ Bayes:  P(y | x, ℋ) = P(x | y, ℋ) P(y | ℋ) / P(x | ℋ)
```

Everything to the right of the bar is held fixed; ℋ is often dropped when it is the same throughout, but it never disappears: every probability is conditional on some assumptions. In model comparison (Chapter 28) it matters, because P(D | ℋ₁) and P(D | ℋ₂) are compared.

**Proportional to.** P(w | D) ∝ P(D | w) P(w) means equal up to a factor that does not depend on w (here 1/P(D)). The missing constant is recovered by normalising over w.

### Densities are not probabilities

For a continuous variable, P(x) usually denotes a **density**: Prob(x ∈ [a, b]) = ∫ₐᵇ P(x) dx. A density has units of 1/(units of x) and can exceed 1: the uniform density on [0, 0.5] equals 2. Under a change of variable y = f(x) (monotone), densities transform with the Jacobian: P_y(y) = P_x(x) |dx/dy|. This is why the location of a density's maximum depends on the parametrisation (a trap in Chapters 22 and 27), while probabilities of events do not.

### Worked example 1 (reading a joint table)

x ∈ {a, b}, y ∈ {0, 1}, joint probabilities:

```text
            y = 0    y = 1   | P(x)
x = a        0.3      0.1    | 0.4
x = b        0.2      0.4    | 0.6
P(y)         0.5      0.5    | 1
```

- Marginals: P(x = a) = 0.3 + 0.1 = 0.4; P(y = 1) = 0.1 + 0.4 = 0.5.
- Conditionals (normalise a row): P(y = 1 | x = a) = 0.1/0.4 = 0.25; P(y = 1 | x = b) = 0.4/0.6 ≈ 0.667. Each row of P(y | x) sums to 1; the column P(y = 1 | ·) = (0.25, 0.667) does not.
- Reverse conditional (normalise a column): P(x = a | y = 1) = 0.1/0.5 = 0.2. Bayes check: P(y=1 | a) P(a) / P(y=1) = 0.25 × 0.4 / 0.5 = 0.2.
- Independence test: P(a) P(y=1) = 0.2 ≠ 0.1 = P(a, y=1), so x and y are dependent.

## Track lengths and index ranges

A sequence, a set, and a random vector are different objects even when typography is compact. Write down the coordinate range before summing or applying a transform. For a binary string x=(1,0,1,1), the weight is 3, the length is 4, and the set of distinct symbols is {0,1}. Collapsing the string to its set loses multiplicity and order, which matters for channel noise, coding, and learning. A notation with subscripts for time and a superscript for length should not be read as exponentiation unless the context actually defines a power.

### Vectors, matrices and sequences

The book prints vectors in bold; these plain-text notes write x for a vector when context makes it clear, with components xₙ, n = 1, …, N.

```text
x = (x₁, …, x_N)        column vector unless stated; xᵀ is its transpose (a row)
xᵀy = ∑ₙ xₙ yₙ          inner product;  ‖x‖ = √(xᵀx)
A_{mn}                   element in row m, column n;  (Ax)_m = ∑ₙ A_{mn} xₙ
xᵀAx = ∑_{m,n} x_m A_{mn} xₙ     quadratic form (a number)
x xᵀ                     outer product (an N×N matrix)
xᴺ or 𝐱 ∈ 𝒜_Xᴺ           a block (string) of N symbols from 𝒜_X; 𝒜_Xᴺ has |𝒜_X|ᴺ elements
x_{1:t}                  the prefix x₁ … x_t (common in sequential and trellis algorithms)
|𝒜|                      number of elements of a set (and |x| = absolute value for a number)
```

Superscripts are overloaded: in 𝒜ᴺ the N means an N-fold Cartesian product, in x⁽ⁿ⁾ it is the label of the n-th data point, and in x² it is a power. Read the surrounding definition.

**Deltas and indicators.** The Kronecker delta δ_{mn} is 1 if m = n and 0 otherwise. The Dirac delta δ(x) is a density with all its mass at 0: ∫ f(x) δ(x − a) dx = f(a). An indicator 𝟙[condition] is 1 when the condition is true, else 0, so Prob(A) = ⟨𝟙[A]⟩.

### Worked example 2 (vector notation)

x = (1, 2, −1), and A has rows (2, 0, 1), (0, 1, 0), (1, 0, 3).

```text
Ax    = (2·1 + 0·2 + 1·(−1),  0 + 2 + 0,  1·1 + 0 + 3·(−1)) = (1, 2, −2)
xᵀAx  = 1·1 + 2·2 + (−1)(−2) = 7
‖x‖   = √(1 + 4 + 1) = √6 ≈ 2.449
trace(x xᵀ) = ∑ xₙ² = 6 = xᵀx
A₁₃ = 1 (row 1, column 3);  A is symmetric, so A₃₁ = 1 too
```

## Match the logarithm to the unit

Use base two for bits and base e for nats. A probability of 1/8 has surprisal 3 bits or ln(8) ≈ 2.079 nats. Entropy averages that quantity with probabilities. A likelihood written as a product is often evaluated by summing logarithms, but normalize separately if you need a distribution, and state how zero-probability outcomes are handled. In entropy sums, the term 0 log 0 is defined by its limiting value 0; the surprisal of an individual impossible outcome is not zero.

### Units and conversions

```text
information content  h(x) = log 1/P(x)          entropy  H(X) = ∑ P(x) log 1/P(x)
base 2  → bits      base e → nats      base 10 → bans (1 ban = 10 decibans)
1 nat = log₂ e = 1.4427 bits      1 bit = ln 2 = 0.6931 nats      1 ban = log₂ 10 = 3.3219 bits
log_b x = ln x / ln b              decibel (power ratio r): 10 log₁₀ r dB
```

In the information-theory chapters, "log" means log₂ unless stated; in the inference and neural-network chapters, ln is the natural log. Two derived quantities recur:

- Binary entropy H₂(p) = p log₂(1/p) + (1 − p) log₂(1/(1−p)), in bits; H₂(0.5) = 1, H₂(0.1) ≈ 0.469.
- Log-odds and log-likelihood ratios, e.g. a = ln[P(x=1)/P(x=0)], so that P(x=1) = 1/(1 + e^{−a}) (the sigmoid σ(a)), and the decoder LLR L = ln[P(0)/P(1)] of Chapters 47–49 (note the opposite sign convention: always check which way round a log-ratio is written).

### Worked example 3 (units)

The distribution P = (1/2, 1/4, 1/8, 1/8) has

```text
H = ½·1 + ¼·2 + ⅛·3 + ⅛·3 = 1.75 bits
  = 1.75 × ln 2 = 1.213 nats
  = 1.75 × log₁₀ 2 = 0.527 bans
```

A likelihood ratio of 4 is 2 bits of evidence, ln 4 = 1.386 nats, log₁₀ 4 = 0.602 bans (6.02 decibans). Written as a power ratio it would be 10 log₁₀ 4 = 6.02 dB, which is why decibans and decibels share numbers.

## Other symbols you will meet

```text
≃  approximately equal (used for asymptotic or leading-order equality)
≈  numerically close            ≡ or :=  defined as
∼  "is distributed as":  x ∼ Normal(μ, σ²)
⟨f(x)⟩ or E[f(x)]               expectation  ∑_x P(x) f(x)  (or ∫ P(x) f(x) dx)
var(x) = ⟨x²⟩ − ⟨x⟩²
Normal(x; μ, σ²) = (2πσ²)^{−1/2} exp(−(x−μ)²/(2σ²))
C(N, r) = N! / (r!(N−r)!)  ("N choose r")
Γ(x)  gamma function, Γ(n) = (n−1)!;   B(a, b) = Γ(a)Γ(b)/Γ(a+b)
argmax_w f(w)   the w at which f is largest (not the largest value itself)
O(g(N))         grows no faster than a constant times g(N)
∂f/∂w, ∇f       partial derivative, gradient vector (∂f/∂w₁, …, ∂f/∂w_N)
σ(a) = 1/(1 + e^{−a})            logistic sigmoid;  tanh(a) = 2σ(2a) − 1
⌈x⌉, ⌊x⌋        ceiling, floor
D_KL(P‖Q) = ∑ P(x) log[P(x)/Q(x)]   relative entropy (not symmetric)
```

## Answered check

**Q:** A likelihood ratio is 4, a log-likelihood ratio is 2, and another tool reports 1.386. Are these necessarily inconsistent? **A:** No. The first is the raw ratio, the second is log₂(4), and the last is approximately ln(4). The decision sign is unaffected by the base, but comparing magnitudes requires matching units.

## Common mistakes / exam traps

- Normalising P(x | y) over y instead of over x.
- Reading P(D | w) as a probability distribution over w. As a function of w it is a likelihood and need not integrate to 1.
- Treating a density value as a probability (a density of 2 is fine; a probability of 2 is not), or forgetting the Jacobian when changing variables.
- Reading 𝒜ᴺ, xᴺ or x⁽ⁿ⁾ as powers.
- Mixing log₂ and ln inside one calculation, e.g. adding a ln-likelihood to an entropy in bits.
- Confusing argmax (a location) with max (a value).
- Writing the LLR with one sign convention and the sigmoid with the other, which flips every decision.
- Dropping ℋ and then comparing probabilities computed under different assumptions.

## Cheat sheet

```text
P(x,y) = P(x|y)P(y);  P(x) = ∑_y P(x,y);  P(y|x) = P(x|y)P(y)/P(x)
normalise over what is LEFT of the bar;  ∝ hides a factor independent of the free variable
density: Prob(a<x<b) = ∫ P(x)dx; units 1/x; P_y(y) = P_x(x)|dx/dy|
x vector, xₙ component, xᵀy inner product, xᵀAx quadratic form, |𝒜ᴺ| = |𝒜|ᴺ
log₂ → bits, ln → nats, log₁₀ → bans;  1 nat = 1.4427 bits;  1 ban = 3.3219 bits
H₂(p) = −p log₂ p − (1−p) log₂(1−p);  0 log 0 = 0
⟨f⟩ = ∑ P f;  var = ⟨x²⟩ − ⟨x⟩²;  Normal(x; μ, σ²) = e^{−(x−μ)²/2σ²}/√(2πσ²)
```

## Practice problems with solutions

**P1.** A table lists P(y | x) with rows x = 1, 2, 3 and columns y = 0, 1. Which sums must equal 1, and what extra information do you need to compute P(x | y = 1)?

**Solution.** Each row must sum to 1 (∑_y P(y | x) = 1 for every x). Columns need not. To get P(x | y = 1) you also need the prior P(x): P(x | y=1) = P(y=1 | x) P(x) / ∑_{x′} P(y=1 | x′) P(x′).

**P2.** Using the joint table of Worked example 1, compute P(x = b | y = 0) and the conditional entropy H(Y | x = b) in bits.

**Solution.** P(x = b | y = 0) = 0.2/0.5 = 0.4. Given x = b, P(y=1) = 2/3 and P(y=0) = 1/3, so H(Y | x = b) = H₂(1/3) = (1/3) log₂ 3 + (2/3) log₂(3/2) = 0.528 + 0.390 = 0.918 bits.

**P3.** Convert 5 nats to bits and 0.3 bans to bits. Which is more evidence?

**Solution.** 5 × 1.4427 = 7.21 bits; 0.3 × 3.3219 = 0.997 bits. The 5 nats is far more.

**P4.** x is uniform on [2, 2.25]. What is the value of its density, and what is Prob(2 ≤ x ≤ 2.1)? If y = 4x, what is the density of y?

**Solution.** Density 1/0.25 = 4 on that interval (larger than 1, which is allowed). Prob = 0.1 × 4 = 0.4. y is uniform on [8, 9] with density P_x(x)|dx/dy| = 4 × 1/4 = 1.

**P5.** An alphabet has 27 symbols (26 letters and space). How many strings x³ ∈ 𝒜³ are there, and how many bits does it take to index one?

**Solution.** 27³ = 19,683 strings (the superscript is a Cartesian power of the set, not a power of a string). log₂ 19,683 = 3 log₂ 27 ≈ 14.26 bits, so 15 bits with a fixed-length code.

**P6.** For a fair six-sided die compute ⟨x⟩, ⟨x²⟩ and var(x).

**Solution.** ⟨x⟩ = 21/6 = 3.5. ⟨x²⟩ = (1 + 4 + 9 + 16 + 25 + 36)/6 = 91/6 ≈ 15.17. var = 91/6 − 49/4 = 182/12 − 147/12 = 35/12 ≈ 2.917.

**P7.** Compute H₂(0.1) in bits and in nats, and explain why H₂(0.9) is the same.

**Solution.** H₂(0.1) = 0.1 log₂ 10 + 0.9 log₂(10/9) = 0.3322 + 0.1368 = 0.469 bits = 0.469 × 0.6931 = 0.325 nats. The formula is symmetric under p ↔ 1 − p (swapping the labels of the two outcomes).

**P8.** x is uniform on (0, 1) and y = x². Find the density of y and check that it integrates to 1. Where is it largest, and does that mean y is "most likely near 0"?

**Solution.** x = √y, dx/dy = 1/(2√y), so P_y(y) = 1/(2√y) on (0, 1). ∫₀¹ (1/2) y^{−1/2} dy = [√y]₀¹ = 1. The density diverges at y = 0, so intervals of fixed width near 0 are indeed more probable for y (Prob(y < 0.01) = Prob(x < 0.1) = 0.1), but the maximiser of a density depends on the parametrisation: in terms of x the density is flat.
