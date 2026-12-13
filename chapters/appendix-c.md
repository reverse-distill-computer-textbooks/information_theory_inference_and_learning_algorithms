# Appendix C · Mathematical tools and numerical scales

## Learning goals

- Do arithmetic and linear algebra over GF(2) and GF(8): XOR addition, polynomial multiplication modulo an irreducible polynomial, rank and null space by Gaussian elimination.
- Use eigenvalues and eigenvectors to analyse Markov chains, state the Perron–Frobenius theorem with its conditions, and read convergence rates from the second eigenvalue.
- Apply first- and second-order perturbation theory to a symmetric matrix's eigenvalues.
- Evaluate one-dimensional and multivariate Gaussian integrals by completing the square.
- Use Stirling's approximation for factorials and binomial coefficients, and keep a table of useful numerical scales for sanity checks.

## C.1 Compute in finite fields, not with integer labels

In GF(2), both subtraction and addition are XOR. An extension such as GF(8) can be represented by binary polynomials of degree less than three, with multiplication reduced modulo an irreducible cubic. Take g(z)=z³+z+1, which has no root in GF(2) and is therefore irreducible as a cubic. Let α denote the class of z. Since α³=α+1, multiplying α by α²+1 gives (α+1)+α=1. Thus α²+1 is its inverse. Polynomial addition and multiplication encode genuine field operations; interpreting the same bit patterns as ordinary integers does not preserve the multiplication table.

**Q:** Would a reducible modulus of the same degree be interchangeable? **A:** No. Its quotient can have nonzero zero divisors, so dividing by every nonzero element is no longer possible.

### The powers of α in GF(8)

Every nonzero element of GF(8) is a power of α (α is a **primitive** element), which turns multiplication into addition of exponents mod 7. Writing elements as bit patterns (coefficients of α², α, 1):

```text
α⁰ = 001   α¹ = 010   α² = 100   α³ = 011 (α+1)
α⁴ = 110 (α²+α)   α⁵ = 111 (α²+α+1)   α⁶ = 101 (α²+1)   α⁷ = 001 = 1
```

Each line is the previous one shifted left, with α³ replaced by α + 1 whenever a carry appears. Example: α⁴ · α⁵ = α⁹ = α² = 100. Check via polynomials: (α² + α)(α² + α + 1) = α⁴ + α³ + α² + α³ + α² + α = α⁴ + α = (α² + α) + α = α² ✓. The inverse of α is α⁶ = α² + 1, as the paragraph above found. Addition is bitwise XOR: α³ + α⁵ = 011 ⊕ 111 = 100 = α².

### Linear algebra over GF(2)

Vectors and matrices with entries in {0, 1}, arithmetic mod 2. Gaussian elimination works as over the reals, but "subtract a multiple of a row" becomes "XOR a row", and no division is ever needed (the only nonzero scalar is 1).

- **Rank**: the number of pivots after elimination. A K × N matrix has rank ≤ min(K, N).
- **Null space** of H (all x with Hx = 0): dimension N − rank(H). For a parity-check matrix this null space *is* the code, so the code has 2^{N − rank} codewords (Chapter 47's point that redundant rows do not change the code).
- A system Gx = b has a unique solution iff rank(G) equals the number of unknowns (the fountain-decoding question of Chapter 50).

Worked example 1. H with rows 11010, 01101, 10111 (N = 5).

```text
row3 ← row3 ⊕ row1:   10111 ⊕ 11010 = 01101
row3 ← row3 ⊕ row2:   01101 ⊕ 01101 = 00000
row1 ← row1 ⊕ row2:   11010 ⊕ 01101 = 10111      (reduced form: pivots in columns 1 and 2)
reduced rows: 10111, 01101, 00000
```

Rank 2 (row 3 = row 1 ⊕ row 2), so the null space has dimension 5 − 2 = 3 and contains 8 vectors. Free variables x₃, x₄, x₅; the reduced rows give x₁ = x₃ ⊕ x₄ ⊕ x₅ and x₂ = x₃ ⊕ x₅. For instance x₃ = 1, x₄ = x₅ = 0 gives x = 11100; check row 1 of H: 1 ⊕ 1 ⊕ 0 ⊕ 0 ⊕ 0 = 0 ✓.

## C.2 Read long-run behavior from eigenvectors and eigenvalues

A matrix eigenvector v has Av=λv rather than rotating to an unrelated direction. Consider the symmetric two-state transition matrix with rows (0.85,0.15) and (0.15,0.85). The constant direction (1,1) has eigenvalue 1, while the difference direction (1,−1) has eigenvalue 0.70. Beginning in the first state means the initial row distribution is half of each direction. After three steps the difference coefficient has shrunk by 0.70³=0.343; the first-state probability is 0.6715. The example explains why the rate of approach to equilibrium depends on the nonstationary modes.

**Q:** Can a negative nonstationary eigenvalue still allow convergence? **A:** Yes, if its magnitude is below one. The signed mode alternates while shrinking.

### Facts to know

- Eigenvalues are the roots of det(A − λI) = 0. For a 2 × 2 matrix: λ² − (trace)λ + det = 0. In general ∑ λᵢ = trace A and ∏ λᵢ = det A.
- A real **symmetric** matrix has real eigenvalues and an orthonormal set of eigenvectors: A = ∑ᵢ λᵢ eᵢ eᵢᵀ (spectral decomposition). Then Aᵗ = ∑ λᵢᵗ eᵢ eᵢᵀ, f(A) = ∑ f(λᵢ) eᵢ eᵢᵀ, and A is **positive definite** (xᵀAx > 0 for x ≠ 0) iff all λᵢ > 0.
- A non-symmetric matrix may have complex eigenvalues and distinct left and right eigenvectors. A Markov chain written with row vectors, p_{t+1} = p_t T, has stationary distribution π = left eigenvector of T with eigenvalue 1 (πT = π). Column-vector conventions (p_{t+1} = T p_t) transpose everything; always state which you use.
- **Power iteration**: repeatedly multiplying a vector by A converges to the dominant eigenvector, with error shrinking like |λ₂/λ₁|ᵗ.

### Perron–Frobenius theorem

Let T be a square matrix with nonnegative entries.

```text
(a) If T is strictly positive (all entries > 0), then it has a real eigenvalue r > 0 such that
    r > |λ| for every other eigenvalue λ; r is simple, and its left and right eigenvectors
    can be chosen with all components strictly positive.
(b) If T is irreducible (every state can reach every other), the same holds except that
    other eigenvalues may have |λ| = r: exactly those of the form r·e^{2πik/d}, where d is the period.
(c) If T is irreducible and aperiodic (primitive: some power Tᵏ is strictly positive), (a) applies to Tᵏ,
    so r strictly dominates.
For a stochastic matrix (rows sum to 1), r = 1 with right eigenvector (1,…,1).
```

Consequence for Markov chains (Chapter 29–30 MCMC): an irreducible, aperiodic finite chain has a unique stationary distribution π > 0, and p_t → π from any start, at a rate governed by the second-largest eigenvalue modulus |λ₂| (the **spectral gap** is 1 − |λ₂|). Periodicity breaks convergence: T with rows (0,1), (1,0) has eigenvalues +1 and −1, and a chain started in state 1 alternates forever. A "lazy" version ½(I + T) has eigenvalues 1 and 0 and converges in one step.

Worked example 2 (three-state chain). Rows of T: (0.5, 0.5, 0), (0.25, 0.5, 0.25), (0, 0.5, 0.5).

```text
stationary:  πT = π with π = (1/4, 1/2, 1/4)
   check first component: 0.25·0.5 + 0.5·0.25 + 0.25·0 = 0.25 ✓
eigenvalues: 1, 0.5, 0          (trace 1.5 = 1 + 0.5 + 0 ✓, det 0 ✓)
start in state 1, p₀ = (1, 0, 0):
   p₁ = (0.5, 0.5, 0),  p₂ = (0.375, 0.5, 0.125),  p₃ = (0.3125, 0.5, 0.1875)
   p_t(state 1) − 1/4 = ½·(0.5)ᵗ for t ≥ 1   (the λ = 0 mode dies after one step)
```

The chain is irreducible (1 ↔ 2 ↔ 3) and aperiodic (it can stay put), so Perron–Frobenius guarantees the convergence seen in the numbers; the distance to π halves each step because λ₂ = 0.5.

## C.3 Estimate effects of a small matrix change

For a real symmetric matrix A with a simple eigenvalue λ and unit eigenvector v, perturbing the matrix to A+εE with symmetric E changes that eigenvalue to first order by ε vᵀEv. This follows by differentiating the eigenvector equation and multiplying by vᵀ; the terms with the eigenvector derivative cancel because vᵀA=λvᵀ. If A=diag(4,1) and E has rows (2,1) and (1,0), the leading starting eigenvector is (1,0), so the leading eigenvalue shifts by 2ε to first order. The off-diagonal terms affect that eigenvalue at higher order in this example and can already move the eigenvector at first order.

**Q:** Can we use any vector in a repeated eigenspace to predict one distinguished eigenvalue derivative? **A:** Not in general. The perturbation must first be resolved on that eigenspace; a single arbitrary vector can give the wrong branch.

### Second order and a numerical check

With orthonormal eigenvectors v_k of A (eigenvalues λ_k), the eigenvalue λᵢ of A + εE is

```text
λᵢ(ε) = λᵢ + ε vᵢᵀEvᵢ + ε² ∑_{k≠i} (v_kᵀEvᵢ)² / (λᵢ − λ_k) + O(ε³)
vᵢ(ε) = vᵢ + ε ∑_{k≠i} [(v_kᵀEvᵢ)/(λᵢ − λ_k)] v_k + O(ε²)
```

The denominators show why near-degenerate eigenvalues are sensitive: small gaps amplify the mixing. For the example above, v_kᵀEvᵢ with v₂ = (0,1) is the off-diagonal entry 1, and λ₁ − λ₂ = 3, so λ₁ ≈ 4 + 2ε + ε²/3. Numerically, at ε = 0.1 the exact largest eigenvalue is 4.20312, first order gives 4.2 and second order 4.20333; at ε = 0.01: exact 4.020033, second order 4.020033.

## C.4 Use orders of magnitude to check claims

Compare large counts by taking logarithms and keeping units explicit. With 70 independent binary choices there are 2⁷⁰ possible configurations, and log₁₀(2⁷⁰)≈21.07, so this is about 1.18×10²¹. Even scanning 10⁹ candidates per second would take about 1.18×10¹² seconds, or about 37,000 years if work scales linearly with candidates. This estimate does not show the problem requires enumeration; it explains why a structural algorithm can be decisive. Likewise, confusion between 2²⁰ bytes and 10⁶ bytes introduces a factor near 1.049, which can matter for storage bounds even if it does not change an order-of-magnitude argument.

**Q:** Which is larger: enumerating one more binary coordinate or making a 10% faster enumerator? **A:** The new coordinate doubles candidate count. At 1.1 times the old throughput, that still gives about 1.82 times the old total scan time.

### Useful numbers

```text
2¹⁰ = 1024 ≈ 10³          2²⁰ = 1.049×10⁶        2³⁰ = 1.074×10⁹        2⁶⁴ = 1.84×10¹⁹
log₁₀ 2 = 0.3010  ⇒  2ⁿ ≈ 10^{0.301 n};   2¹⁰⁰ ≈ 1.27×10³⁰
ln 2 = 0.6931     log₂ e = 1.4427     log₂ 10 = 3.3219     e = 2.71828     √(2π) = 2.5066
factor 2 in power = 3.01 dB;  factor 10 = 10 dB
1 year ≈ 3.16×10⁷ s;   13.8 billion years ≈ 4.35×10¹⁷ s
Avogadro's number ≈ 6.02×10²³;   atoms in the observable universe ~ 10⁸⁰ (rough estimate)
log₂ 52! ≈ 225.6 bits   (information in a well-shuffled deck of cards)
Shannon limit for the Gaussian channel at vanishing rate: Eb/N0 ≥ ln 2 = −1.59 dB
```

How to use them: convert every count to a power of 2 or 10, add exponents, and compare with a physical budget (seconds, atoms, operations per second). A claim that needs more than about 10²⁰ elementary operations is out of reach for brute force; one that needs 2¹²⁸ is out of reach forever.

## Gaussian integrals

### One dimension

```text
∫ exp(−x²/(2σ²)) dx = √(2πσ²)                          (over the whole real line)
∫ exp(−a x² + b x) dx = √(π/a) · exp(b²/(4a)),   a > 0   (complete the square)
for x ∼ Normal(μ, σ²):  ⟨x⟩ = μ, ⟨(x−μ)²⟩ = σ², ⟨(x−μ)⁴⟩ = 3σ⁴, odd central moments 0
```

Derivation of the first: I² = ∫∫ e^{−(x²+y²)/(2σ²)} dx dy = ∫₀^{2π} ∫₀^∞ e^{−r²/(2σ²)} r dr dθ = 2π σ², so I = √(2πσ²). The second follows from −ax² + bx = −a(x − b/(2a))² + b²/(4a) and a shift of x.

### Many dimensions

For a symmetric positive-definite N × N matrix A and vector b:

```text
∫ exp(−½ xᵀAx + bᵀx) dᴺx = (2π)^{N/2} det(A)^{−1/2} exp(½ bᵀA⁻¹b)
```

Derivation: complete the square, −½xᵀAx + bᵀx = −½(x − A⁻¹b)ᵀA(x − A⁻¹b) + ½bᵀA⁻¹b; rotate to A's eigenvectors, where the integral factorises into N one-dimensional integrals ∏ √(2π/λᵢ) = (2π)^{N/2}/√det A. Consequences: the multivariate normal density is det(2πΣ)^{−1/2} exp(−½(x−μ)ᵀΣ⁻¹(x−μ)), and the **Laplace approximation** (Chapter 27) of ∫ e^{−f(x)} dx about a minimum x* with Hessian A is e^{−f(x*)} (2π)^{N/2} det(A)^{−1/2}.

Worked example 3. A with rows (2, 1), (1, 2), b = (1, 0).

```text
det A = 3,   A⁻¹ = (1/3)·[[2, −1], [−1, 2]],   bᵀA⁻¹b = 2/3
integral = (2π)/√3 · exp(1/3) = 3.6276 × 1.3956 = 5.0627
```

A brute-force grid sum over [−10, 10]² (spacing 0.01) gives 5.06272, agreeing to all printed digits.

## Stirling's approximation and binomial coefficients

```text
ln N! = N ln N − N + ½ ln(2πN) + 1/(12N) − …
N! ≃ √(2πN) (N/e)ᴺ
```

Sketch: N! = Γ(N+1) = ∫₀^∞ xᴺ e^{−x} dx = ∫ e^{N ln x − x} dx. The exponent peaks at x = N with second derivative −1/N; the Laplace approximation (Gaussian integral above) gives e^{N ln N − N} √(2πN). The crude form N ln N − N already follows from ln N! = ∑ ln k ≈ ∫₁ᴺ ln x dx.

Numbers: ln 10! = 15.1044; N ln N − N = 13.0259; adding ½ ln(20π) gives 15.0961, error 0.0083 ≈ 1/(12·10). At N = 100 the error is 0.00083.

For binomial coefficients with r = pN:

```text
log₂ C(N, r) ≃ N H₂(p) − ½ log₂(2πN p(1−p))         H₂(p) = −p log₂ p − (1−p) log₂(1−p)
crude form:  C(N, r) ≈ 2^{N H₂(r/N)}
```

This is the link between counting and entropy used in Chapters 4–10 (typical sets, the noisy-channel coding theorem, Hamming balls). Example: log₂ C(100, 10) = 43.977 exactly; N H₂(0.1) = 46.900; with the correction −½ log₂(2π × 100 × 0.09) = −2.911 it becomes 43.989.

## Common mistakes / exam traps

- Multiplying GF(8) bit patterns as integers (3 × 3 = 9) instead of as polynomials modulo the irreducible polynomial (α³ · α³ = α⁶ = 101).
- Forgetting that over GF(2) a sum of identical rows is zero, so "visibly different" rows can still be dependent; always compute the rank.
- Taking the stationary distribution as a right eigenvector in the row-vector convention (that eigenvector is the all-ones vector).
- Applying Perron–Frobenius conclusions to a periodic or reducible chain.
- Using first-order perturbation when the first-order term is zero (then the ε² term is the leading change), or using it at a degenerate eigenvalue.
- Writing the Gaussian integral as √(2π/σ²) or dropping det(A)^{−1/2} in N dimensions; the matrix in the exponent is the inverse covariance.
- Using N H₂(p) for log₂ C(N, pN) when the ½ log₂ N correction matters (small N, or when comparing quantities that differ by O(log N)).

## Cheat sheet

```text
GF(2): + = − = XOR;  rank by XOR elimination;  dim null(H) = N − rank(H)
GF(8), α³ = α+1:  α..α⁶ = 010,100,011,110,111,101;  α⁷ = 1;  α⁻¹ = α⁶
eigen: det(A−λI)=0;  ∑λ = trace, ∏λ = det;  symmetric ⇒ real λ, orthonormal e, A = ∑ λ e eᵀ
Markov (row vectors): πT = π;  error ∝ |λ₂|ᵗ;  spectral gap 1 − |λ₂|
Perron–Frobenius: positive/primitive ⇒ simple dominant r > 0 with positive eigenvector
perturbation: δλᵢ = ε vᵢᵀEvᵢ + ε² ∑_{k≠i} (v_kᵀEvᵢ)²/(λᵢ−λ_k)
∫e^{−x²/2σ²} = √(2πσ²);  ∫e^{−ax²+bx} = √(π/a) e^{b²/4a}
∫e^{−½xᵀAx+bᵀx} = (2π)^{N/2} |A|^{−1/2} e^{½bᵀA⁻¹b}
ln N! ≈ N ln N − N + ½ ln 2πN;  log₂ C(N,pN) ≈ N H₂(p) − ½ log₂(2πN p(1−p))
2¹⁰≈10³, log₁₀2 = 0.301, ln2 = 0.693, 1 yr ≈ 3.16×10⁷ s, 3 dB ≈ ×2
```

## Practice problems with solutions

**P1 (GF(8)).** With α³ = α + 1, compute (α + 1)(α² + α) using the power table and by direct polynomial multiplication, and find the inverse of α⁵.

**Solution.** α + 1 = α³ and α² + α = α⁴, so the product is α⁷ = 1. Directly: (α + 1)(α² + α) = α³ + α² + α² + α = α³ + α = (α + 1) + α = 1 ✓. Inverse of α⁵ is α² (since α⁷ = 1), i.e. bit pattern 100. Check: α⁵ · α² = α⁷ = 1.

**P2 (GF(2) rank).** Find the rank of the matrix with rows 1100, 0110, 0011, 1001 over GF(2), and the number of solutions of Hx = 0.

**Solution.** Row 4 ⊕ row 1 = 0101; ⊕ row 2 = 0011; ⊕ row 3 = 0000. So row 4 is the sum of the other three, which are clearly independent (staircase pivots): rank 3. Null space dimension 4 − 3 = 1: two solutions, 0000 and 1111 (every row has even weight, so 1111 satisfies all checks).

**P3 (eigenvalues).** Find the eigenvalues and unit eigenvectors of A with rows (2, 1), (1, 2), check trace and determinant, and write A¹⁰ applied to (1, 0).

**Solution.** λ² − 4λ + 3 = 0 ⇒ λ = 1, 3; eigenvectors (1, −1)/√2 and (1, 1)/√2. Trace 4 = 1 + 3, det 3 = 1 × 3 ✓. (1, 0) = ½(1, 1) + ½(1, −1), so A¹⁰(1, 0) = ½·3¹⁰(1, 1) + ½(1, −1) = (29525, 29524).

**P4 (two-state chain).** A chain moves 1 → 2 with probability 0.1 and 2 → 1 with probability 0.3 (row-vector convention). Find π, the second eigenvalue, and the number of steps after which the deviation from π is below 1% of its initial size.

**Solution.** Balance π₁ × 0.1 = π₂ × 0.3 ⇒ π = (0.75, 0.25). Trace = 0.9 + 0.7 = 1.6 = 1 + λ₂ ⇒ λ₂ = 0.6. Deviation scales as 0.6ᵗ: 0.6⁹ = 0.0101 (just above 1%), 0.6¹⁰ = 0.0060, so 10 steps.

**P5 (Perron–Frobenius conditions).** For each matrix say whether a finite Markov chain with that transition matrix converges to a unique stationary distribution from every start: (a) rows (0, 1), (1, 0); (b) rows (1, 0), (0.5, 0.5); (c) rows (0.5, 0.5), (1, 0).

**Solution.** (a) Irreducible but period 2: eigenvalues ±1, no convergence (it alternates). (b) Reducible (state 1 is absorbing, state 2 cannot be reached from 1): still converges to (1, 0) from every start, but π is not strictly positive, so the strong Perron–Frobenius conclusions do not apply. (c) Irreducible and aperiodic (state 1 has a self-loop): converges to the unique π. Solve π₁ = 0.5π₁ + π₂, π₁ + π₂ = 1 ⇒ π = (2/3, 1/3); eigenvalues 1 and trace − 1 = −0.5.

**P6 (Gaussian integral).** Evaluate ∫ exp(−3x² + 2x) dx over the real line, and the two-dimensional integral of exp(−½xᵀAx) with A = diag(4, 9).

**Solution.** a = 3, b = 2: √(π/3) e^{4/12} = 1.0233 × 1.3956 = 1.4282 (a numerical quadrature gives the same). Two dimensions: (2π)/√(4 × 9) = 2π/6 = 1.0472, the product of √(2π/4) and √(2π/9).

**P7 (Stirling).** Estimate ln 20! with the full Stirling formula, and log₂ C(200, 20) with and without the correction term. Compare with the exact values 42.3356 and 90.382.

**Solution.** 20 ln 20 − 20 + ½ ln(40π) = 59.9146 − 20 + 2.4168 = 42.3315 (error 0.0042 ≈ 1/240). H₂(0.1) = 0.46900, so N H₂ = 93.80 bits, too big by 3.4; correction −½ log₂(2π × 200 × 0.09) = −½ log₂(113.1) = −3.41, giving 90.39, within 0.01 of the exact 90.382.

**P8 (perturbation, zero first-order term).** A = diag(3, 1), E with rows (0, 1), (1, 0). Find the change in the largest eigenvalue of A + εE to order ε², and compare with the exact eigenvalue.

**Solution.** First order: v₁ᵀEv₁ = E₁₁ = 0. Second order: (v₂ᵀEv₁)²/(λ₁ − λ₂) = 1²/2, so λ₁ ≈ 3 + ε²/2. Exact: eigenvalues of rows (3, ε), (ε, 1) are 2 ± √(1 + ε²), so λ₁ = 2 + √(1 + ε²) = 3 + ε²/2 − ε⁴/8 + …, agreeing to order ε².
