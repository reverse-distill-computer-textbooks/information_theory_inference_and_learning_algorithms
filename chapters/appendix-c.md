# Appendix C · Mathematical tools and numerical scales

## C.1 Compute in finite fields, not with integer labels

In GF(2), both subtraction and addition are XOR. An extension such as GF(8) can be represented by binary polynomials of degree less than three, with multiplication reduced modulo an irreducible cubic. Take g(z)=z³+z+1, which has no root in GF(2) and is therefore irreducible as a cubic. Let α denote the class of z. Since α³=α+1, multiplying α by α²+1 gives (α+1)+α=1. Thus α²+1 is its inverse. Polynomial addition and multiplication encode genuine field operations; interpreting the same bit patterns as ordinary integers does not preserve the multiplication table.

**Q:** Would a reducible modulus of the same degree be interchangeable? **A:** No. Its quotient can have nonzero zero divisors, so dividing by every nonzero element is no longer possible.

## C.2 Read long-run behavior from eigenvectors and eigenvalues

A matrix eigenvector v has Av=λv rather than rotating to an unrelated direction. Consider the symmetric two-state transition matrix with rows (0.85,0.15) and (0.15,0.85). The constant direction (1,1) has eigenvalue 1, while the difference direction (1,−1) has eigenvalue 0.70. Beginning in the first state means the initial row distribution is half of each direction. After three steps the difference coefficient has shrunk by 0.70³=0.343; the first-state probability is 0.6715. The example explains why the rate of approach to equilibrium depends on the nonstationary modes.

**Q:** Can a negative nonstationary eigenvalue still allow convergence? **A:** Yes, if its magnitude is below one. The signed mode alternates while shrinking.

## C.3 Estimate effects of a small matrix change

For a real symmetric matrix A with a simple eigenvalue λ and unit eigenvector v, perturbing the matrix to A+εE with symmetric E changes that eigenvalue to first order by ε vᵀEv. This follows by differentiating the eigenvector equation and multiplying by vᵀ; the terms with the eigenvector derivative cancel because vᵀA=λvᵀ. If A=diag(4,1) and E has rows (2,1) and (1,0), the leading starting eigenvector is (1,0), so the leading eigenvalue shifts by 2ε to first order. The off-diagonal terms affect that eigenvalue at higher order in this example and can already move the eigenvector at first order.

**Q:** Can we use any vector in a repeated eigenspace to predict one distinguished eigenvalue derivative? **A:** Not in general. The perturbation must first be resolved on that eigenspace; a single arbitrary vector can give the wrong branch.

## C.4 Use orders of magnitude to check claims

Compare large counts by taking logarithms and keeping units explicit. With 70 independent binary choices there are 2⁷⁰ possible configurations, and log₁₀(2⁷⁰)≈21.07, so this is about 1.18×10²¹. Even scanning 10⁹ candidates per second would take about 1.18×10¹² seconds, or about 37,000 years if work scales linearly with candidates. This estimate does not show the problem requires enumeration; it explains why a structural algorithm can be decisive. Likewise, confusion between 2²⁰ bytes and 10⁶ bytes introduces a factor near 1.049, which can matter for storage bounds even if it does not change an order-of-magnitude argument.

**Q:** Which is larger: enumerating one more binary coordinate or making a 10% faster enumerator? **A:** The new coordinate doubles candidate count. At 1.1 times the old throughput, that still gives about 1.82 times the old total scan time.
