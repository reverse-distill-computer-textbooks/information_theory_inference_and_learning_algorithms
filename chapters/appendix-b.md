# Appendix B · Statistical physics for inference

## Learning goals

- Derive the Boltzmann distribution as the maximum-entropy distribution at fixed mean energy, and translate any posterior into energy/partition-function language.
- Use ln Z as a generating function: mean energy, energy variance and heat capacity as derivatives with respect to β.
- Define free energy and entropy, prove the variational inequality F[Q] ≥ F, and connect it to the evidence and to variational methods (Chapter 33).
- Explain why fluctuations shrink like 1/√N in large systems, and distinguish a finite-size crossover from a true phase transition (first-order and continuous examples).
- Compute an evidence by thermodynamic integration, the annealing route to P(D).

Units: Boltzmann's constant is set to 1, temperature T = 1/β, energies are dimensionless, logarithms are natural (entropies in nats).

## B.1 How a phase transition differs from a finite crossover

A statistical model can assign weights proportional to exp(−βE) to configurations, with the partition function normalizing those weights. The role of β is to change the tradeoff between lower energy and the number of alternative states. This is useful when physical models and probability-based algorithms share a mathematical form, but a very steep curve in one small experiment does not establish a nonanalytic limit.

Consider a toy sequence of systems indexed by N. One group contains a single state with energy 0; the other contains 2ᴺ states of energy N. The total weight ratio of the second group to the first is exp[N(ln 2−β)]. For β<ln 2, the second group dominates as N grows. For β>ln 2, the first dominates. At equality the two groups have equal total weight. At each finite N the probability of either group is smooth in β; the step appears only after taking the size limit.

Use this separation when looking at decoding or inference thresholds: a finite-size curve can suggest a threshold, but its slope and location can depend on the sizes tested, the ensemble, and the metric used to declare success. Do not transfer a critical value from a toy model to a different algorithm.

**Q:** Why does a higher-energy group ever win? **A:** Its exponentially larger multiplicity can outweigh the lower weight per configuration. The exponent compares log multiplicity per unit size with the energy penalty per unit size.

### Worked example 1 (the toy model in numbers)

The probability of the high-energy group is P_high = 1/(1 + exp[−N(ln 2 − β)]), with ln 2 = 0.6931:

```text
β           0.60     0.65     0.69     0.70     0.75     0.80
N = 10     0.7174   0.6062   0.5079   0.4829   0.3616   0.2557
N = 100    0.9999   0.9868   0.5780   0.3351   0.0034   0.0000
```

At N = 10 the change is a gentle slope; at N = 100 nearly all of it happens between β = 0.65 and 0.75. Take the limit of the quantities per unit size:

```text
Z_N = 1 + 2ᴺ e^{−βN}                 (1/N) ln Z_N → max(0, ln 2 − β)
free energy per unit size  F/N = −(1/(βN)) ln Z_N → min(0, 1 − (ln 2)/β)
energy per unit size  ⟨E⟩/N → 1 for β < ln 2,  0 for β > ln 2
entropy per unit size  S/N → ln 2 for β < ln 2,  0 for β > ln 2
```

F/N is continuous at β_c = ln 2 but has a kink (its derivative jumps), and the energy per unit size jumps by 1: a **first-order transition** with "latent heat" 1 per unit size. At finite N everything is analytic; the singularity is a property of the N → ∞ limit. Example: at β = 0.5, F/N → 1 − 0.6931/0.5 = −0.386; at β = 0.8, F/N → 0.

## The Boltzmann distribution and the partition function

### Maximum entropy at fixed mean energy

Among all distributions P(x) over states x with energy E(x) and a prescribed mean ∑ P(x) E(x) = Ē, which has the largest entropy S = −∑ P ln P? Maximise

```text
𝓛 = −∑ P ln P − β(∑ P E − Ē) − λ(∑ P − 1)
∂𝓛/∂P(x) = −ln P(x) − 1 − β E(x) − λ = 0   ⇒   P(x) = e^{−βE(x)} / Z(β)
Z(β) = ∑_x e^{−βE(x)}       (partition function; for continuous x replace ∑ by ∫)
```

β is the Lagrange multiplier fixing the mean energy; T = 1/β. At β = 0 all states are equally likely; as β → ∞ the distribution concentrates on the ground states (minimum E).

### The inference dictionary

Any positive distribution can be written in Boltzmann form, so physics vocabulary transfers directly to Bayesian inference:

```text
posterior          P(w | D) = P(D | w) P(w) / P(D)
energy             E(w) = −ln[P(D | w) P(w)]          (lower energy = more plausible)
partition function Z = ∑_w e^{−E(w)} = P(D)           (the evidence, at β = 1)
free energy        F = −ln Z = −ln P(D)
tempered posterior P_β(w) ∝ P(D | w)^β P(w)          (β = 0: prior, β = 1: posterior)
```

Simulated annealing (Chapter 30), tempering, thermodynamic integration (below), mean-field theory (Chapter 33) and the Ising-model chapters (31, 32) all use this dictionary.

### ln Z generates the moments of the energy

Differentiate ln Z(β) = ln ∑ e^{−βE}:

```text
∂ ln Z/∂β   = −∑ E e^{−βE}/Z = −⟨E⟩
∂² ln Z/∂β² = ⟨E²⟩ − ⟨E⟩² = var(E) ≥ 0          (so ln Z is convex in β)
heat capacity C = ∂⟨E⟩/∂T = −β² ∂⟨E⟩/∂β = β² var(E)
```

So the mean energy and its fluctuations, which are expectations requiring sums over all states, follow from one function. More generally, adding a field term −hφ(x) to the energy makes ∂ ln Z/∂(βh) = ⟨φ⟩: the derivative of ln Z with respect to a coupling gives the mean of the quantity it couples to (used for Ising magnetisation in Chapter 31).

### Worked example 2 (a two-level spin)

A spin s ∈ {+1, −1} in field h has E = −hs. Then

```text
Z = e^{βh} + e^{−βh} = 2 cosh(βh)
⟨s⟩ = tanh(βh),   ⟨E⟩ = −h tanh(βh)
var(E) = h² sech²(βh),   C = (βh)² sech²(βh)
```

At βh = 1: ⟨s⟩ = tanh 1 = 0.7616, var(E)/h² = sech² 1 = 0.4200, C = 0.4200, ln Z = ln(2 cosh 1) = 1.1269. The heat capacity per spin, x² sech² x with x = βh, peaks near x ≈ 1.20 at about 0.439: a smooth bump, not a transition.

## Free energy, entropy and the variational principle

### Definitions and relations

```text
F = −T ln Z = −(1/β) ln Z                     free energy
S = −∑ P ln P = β(⟨E⟩ − F) = β⟨E⟩ + ln Z     entropy (nats)
F = ⟨E⟩ − T S                                 energy minus temperature × entropy
⟨E⟩ = ∂(βF)/∂β,   S = β² ∂F/∂β = −∂F/∂T
```

Derivation of S: ln P(x) = −βE(x) − ln Z, so −∑ P ln P = β⟨E⟩ + ln Z. Low temperature favours low energy; high temperature favours high entropy; minimising F balances the two, which is exactly the trade-off in the toy model of B.1.

### The variational free energy

For any trial distribution Q(x) define F[Q] = ⟨E⟩_Q − T S[Q]. Then

```text
β F[Q] = ∑ Q (βE + ln Q) = ∑ Q ln[Q / e^{−βE}] = ∑ Q ln[Q / (Z P)]
       = −ln Z + D_KL(Q ‖ P)
⇒ F[Q] = F + T · D_KL(Q ‖ P) ≥ F,   with equality iff Q = P
```

This **Gibbs inequality** is the basis of variational inference: minimise F[Q] over a tractable family (e.g. factorised Q, Chapter 33) to get both an approximation to P and an upper bound on −ln Z, i.e. a lower bound on the log evidence ln P(D) at β = 1.

### Worked example 3 (three states)

Energies 0, 1, 2, β = 1:

```text
Z = 1 + e^{−1} + e^{−2} = 1.5032          F = −ln Z = −0.4076
P = (0.6652, 0.2447, 0.0900)               ⟨E⟩ = 0.4248,  S = 0.8324
check: ⟨E⟩ − S = 0.4248 − 0.8324 = −0.4076 = F
trial Q uniform: ⟨E⟩_Q = 1, S[Q] = ln 3 = 1.0986, F[Q] = −0.0986 ≥ F
D_KL(Q‖P) = F[Q] − F = 0.3090  (direct computation of ∑ Q ln(Q/P) gives the same)
```

## Fluctuations in large systems

For N independent identical subsystems, Z_N = Z₁ᴺ, so ln Z_N = N ln Z₁. Every derivative scales with N: ⟨E⟩ ∝ N and var(E) ∝ N, so

```text
standard deviation of E / ⟨E⟩  ∝  √N / N = 1/√N
```

With interactions the same holds away from critical points, because correlations are short-ranged and the system behaves like many nearly independent blocks. Consequences:

- In a large system the energy (and entropy) per unit size is sharply defined: almost all probability sits on states with energy within O(√N) of ⟨E⟩. This is the physics version of the typical set of Chapter 4.
- Probabilities of macroscopic states are dominated by exp[−N(f)] with a "free energy per unit size" f, so the state with the lowest f wins overwhelmingly, which is why limits become sharp.
- Near a continuous transition, fluctuations become large and long-ranged and the 1/√N rule fails; susceptibilities and heat capacities can grow without bound.

Worked example 4. N spins as in Worked example 2 with βh = 1: ⟨E⟩ = −0.7616 Nh, sd(E) = √(0.4200 N) h. For N = 100: ⟨E⟩ = −76.2h, sd = 6.48h, relative 8.5%. For N = 10⁴: −7616h, sd = 64.8h, relative 0.85%. A hundredfold increase in N gives a tenfold reduction in relative fluctuation.

## The mean-field Ising model: a continuous transition

Spins sᵢ = ±1, energy E(s) = −(J/2) ∑_{i,j neighbours} sᵢ sⱼ − h ∑ sᵢ, each spin with z neighbours. Mean-field theory approximates P by a factorised Q(s) = ∏ qᵢ(sᵢ) with mean magnetisation m per spin, and minimises F[Q] (Chapter 33). Each spin then feels an effective field Jzm + h, giving the self-consistency equation

```text
m = tanh(β(Jzm + h))
```

At h = 0, m = 0 is always a solution. Expanding tanh x ≈ x − x³/3 with a = βJz:

```text
m = a m − (a m)³/3   ⇒   m = 0  or  m² = 3(a − 1)/a³
```

Nonzero solutions exist only for a > 1, i.e. β > β_c = 1/(Jz). Below β_c (high temperature) the minimum of F[Q] is at m = 0; above it the m = 0 solution becomes a maximum and two symmetric minima ±m appear. m rises continuously from 0, like √(a − 1) just past the critical point: a **continuous (second-order)** transition, unlike the first-order jump of B.1.

Worked example 5 (solving the mean-field equation by iteration, m ← tanh(a m), h = 0, starting from m = 1):

```text
a = βJz    0.8     1.1      1.5      2.0
m          0       0.5029   0.8586   0.9575
small-m formula √(3(a−1)/a³):   —   0.4748   0.6667   0.6124
```

The expansion is accurate only just above a = 1 (at a = 1.1 it is within about 6%); far above, use the full equation. With h ≠ 0 the transition is smoothed out: m > 0 for every β.

Lessons for inference and coding: decoders of sparse-graph codes have thresholds that behave like phase transitions in the large-block limit (Chapters 47–50), annealing schedules can get stuck when a first-order transition separates good and bad states, and mean-field solutions can break symmetry (pick +m or −m) in ways the exact posterior does not.

## Thermodynamic integration

Define Z(β) = ∑_w P(w) P(D | w)^β, so Z(0) = 1 and Z(1) = P(D). Then

```text
d ln Z(β)/dβ = ∑ P(w) P(D|w)^β ln P(D|w) / Z(β) = ⟨ln P(D | w)⟩_β
⇒ ln P(D) = ∫₀¹ ⟨ln P(D | w)⟩_β dβ
```

where ⟨·⟩_β is the expectation under the tempered posterior. In practice one runs Monte Carlo (Chapters 29–30) at a ladder of β values, estimates the mean log-likelihood at each, and integrates numerically. It works because estimating a mean is easy, while estimating Z directly (an average of a likelihood that is huge in a tiny region) is hard.

Worked example 6. A coin with unknown bias θ, uniform prior, data: heads, heads, tails. Exact evidence P(D) = ∫ θ²(1 − θ) dθ = 1/12, ln P(D) = −2.4849. The tempered posterior is ∝ θ^{2β}(1 − θ)^β, and ⟨2 ln θ + ln(1 − θ)⟩_β integrated over β from 0 to 1 by numerical quadrature (2001 β values, a fine θ grid) gives −2.48491, matching. At β = 0 the integrand is the prior mean of the log-likelihood, 2(−1) + (−1) = −3, below the final value, as convexity of ln Z requires (the integrand increases with β).

## Common mistakes / exam traps

- Calling a steep finite-N curve a phase transition; nonanalyticity needs N → ∞.
- Sign slips: ⟨E⟩ = −∂ ln Z/∂β (minus), F = −T ln Z (minus).
- Forgetting that F[Q] ≥ F gives a *lower* bound on ln Z (an upper bound on −ln Z), not an upper bound on ln Z.
- Writing S = ⟨E⟩ − F without the factor β (it is S = β(⟨E⟩ − F)).
- Assuming the energy is the negative log-likelihood alone; in the inference dictionary it includes the prior.
- Using the small-m formula of mean-field theory far from the critical point.
- Treating the mean-field critical temperature as exact; mean-field theory overestimates ordering, and in one dimension the true Ising model has no finite-temperature transition at all.
- Integrating ⟨ln L⟩_β with too few β points near β = 0, where it changes fastest.

## Cheat sheet

```text
P(x) = e^{−βE(x)}/Z,  Z = ∑ e^{−βE};  max-entropy at fixed ⟨E⟩;  T = 1/β
⟨E⟩ = −∂lnZ/∂β;  var E = ∂²lnZ/∂β²;  C = β² var E
F = −T ln Z = ⟨E⟩ − TS;  S = β⟨E⟩ + ln Z
F[Q] = ⟨E⟩_Q − T S[Q] = F + T·D_KL(Q‖P) ≥ F
inference: E(w) = −ln P(D|w)P(w), Z = P(D), F = −ln P(D)
N independent: ln Z_N = N ln Z₁; relative fluctuations ∝ 1/√N
two-level spin: Z = 2cosh βh, ⟨s⟩ = tanh βh, var E = h² sech² βh
mean field: m = tanh(β(Jzm+h)); β_c = 1/(Jz); m² ≈ 3(a−1)/a³ near a = βJz = 1
first order: jump in ⟨E⟩/N (kink in F/N); continuous: m → 0 continuously
ln P(D) = ∫₀¹ ⟨ln P(D|w)⟩_β dβ   (thermodynamic integration)
```

## Practice problems with solutions

**P1 (two-level system).** A system has two states with energies 0 and ε. Find Z, P(upper state), ⟨E⟩ and the heat capacity. Evaluate at βε = 2.

**Solution.** Z = 1 + e^{−βε}; P(upper) = e^{−βε}/(1 + e^{−βε}) = 1/(1 + e^{βε}); ⟨E⟩ = ε/(1 + e^{βε}). var(E) = ε² P(1 − P), so C = (βε)² P(1 − P). At βε = 2: P = 1/(1 + e²) = 0.1192, ⟨E⟩ = 0.1192ε, C = 4 × 0.1192 × 0.8808 = 0.420.

**P2 (derivation).** Starting from Z = ∑ e^{−βE}, prove S = β⟨E⟩ + ln Z and hence F = ⟨E⟩ − TS.

**Solution.** P(x) = e^{−βE(x)}/Z gives −ln P(x) = βE(x) + ln Z. Average under P: S = −∑ P ln P = β⟨E⟩ + ln Z. Multiply by T = 1/β: TS = ⟨E⟩ + T ln Z = ⟨E⟩ − F, so F = ⟨E⟩ − TS.

**P3 (variational bound).** For energies (0, 1, 2) at β = 1 (Worked example 3), evaluate F[Q] for Q = (0.7, 0.2, 0.1) and confirm F[Q] ≥ F.

**Solution.** ⟨E⟩_Q = 0.2 + 0.2 = 0.4. S[Q] = −(0.7 ln 0.7 + 0.2 ln 0.2 + 0.1 ln 0.1) = 0.2497 + 0.3219 + 0.2303 = 0.8018. F[Q] = 0.4 − 0.8018 = −0.4018 ≥ −0.4076 = F. The gap 0.0058 is D_KL(Q‖P): Q is close to P = (0.665, 0.245, 0.090).

**P4 (toy transition).** In the toy model of B.1, at what β is P_high = 0.9 when N = 50? How does the width of the region where P_high goes from 0.9 to 0.1 scale with N?

**Solution.** P_high = 0.9 ⇔ N(ln 2 − β) = ln 9 = 2.197 ⇒ β = 0.6931 − 2.197/50 = 0.6492. By symmetry P_high = 0.1 at β = 0.6931 + 0.0439 = 0.7371. Width = 2 ln 9/N = 4.39/N: it shrinks like 1/N, becoming a step only as N → ∞.

**P5 (fluctuations).** N independent two-level spins (Worked example 2) at βh = 0.5. Find the relative fluctuation sd(E)/|⟨E⟩| as a function of N, and the N needed to make it 1%.

**Solution.** ⟨E⟩ = −Nh tanh 0.5 = −0.4621 Nh; var(E) = N h² sech² 0.5 = 0.7864 N h². Ratio = √(0.7864 N)/(0.4621 N) = 1.919/√N. For 1%: √N = 191.9, N ≈ 36,800.

**P6 (mean field).** For the mean-field Ising model at h = 0, find β_c when J = 1 and z = 4, and estimate m at β = 0.3 both with the small-m formula and by solving m = tanh(1.2 m) iteratively.

**Solution.** β_c = 1/(Jz) = 0.25. At β = 0.3, a = βJz = 1.2. Small-m: m² = 3 × 0.2/1.728 = 0.347, m ≈ 0.589. Iteration from m = 1: tanh(1.2) = 0.834, tanh(1.0) = 0.762, tanh(0.914) = 0.723, … converging to m ≈ 0.659. The expansion underestimates m by about 10% this far from a = 1.

**P7 (thermodynamic integration).** Show that ⟨ln P(D | w)⟩_β is non-decreasing in β, and explain why the integrand at β = 0 gives a lower bound on ln P(D).

**Solution.** d⟨ln L⟩_β/dβ = d² ln Z/dβ² = var_β(ln L) ≥ 0, by the same calculation as ∂² ln Z/∂β² = var(E) with E replaced by −ln L. Since the integrand is non-decreasing on [0, 1], its integral is at least its value at β = 0: ln P(D) ≥ ⟨ln P(D | w)⟩_prior, which is also Jensen's inequality applied to ln ⟨L⟩_prior. In Worked example 6: −2.485 ≥ −3.

**P8 (heat capacity and variance).** A model at β = 1 has mean energy 4.0 at β = 0.99 and 3.9 at β = 1.01. Estimate var(E) and C at β = 1.

**Solution.** var(E) = −∂⟨E⟩/∂β ≈ −(3.9 − 4.0)/(1.01 − 0.99) = 0.1/0.02 = 5.0. C = β² var(E) = 5.0. (A finite-difference estimate of a derivative is exactly how heat-capacity peaks are located in simulations, and a peak growing with N signals a transition.)
