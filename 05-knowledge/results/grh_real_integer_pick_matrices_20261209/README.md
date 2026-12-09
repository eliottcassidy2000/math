# GRH from real integer Pick matrices, without dilation or bias

2026-12-09. An alternative to the [split-prime one-sided filter](../grh_split_prime_one_sided_conductor_20261209/README.md) and its [compact-filter obstruction](../grh_split_prime_one_sided_conductor_20261209/FILTERS.md), and a different data set from the [positive Li moments](../grh_positive_tournament_moments_prime_only_polynomial_samples_20261208.md). It is a Pick criterion, not an independent proof of general GRH. For Dirichlet functions all the resulting positive-matrix assertions follow from [the verified Dirichlet GRH result](https://math.mit.edu/~drew/shortgrh/).

## The test

Let K be a number field of degree d, discriminant D in absolute value, and signature (r_1,r_2). Use the entire completion
\[
 \Xi_K(s)=s(s-1)D^{s/2}
 \Gamma_{\mathbb R}(s)^{r_1}\Gamma_{\mathbb C}(s)^{r_2}\zeta_K(s),\qquad
 G_K(z)=\Xi_K'/\Xi_K(1/2+z).
\]
The constant used in \(\Gamma_{\mathbb C}\) is irrelevant. Choose any strictly increasing positive integer sequence s_j≥10 with Σ1/s_j=∞; in particular use all integers starting at 10. Put z_j=s_j−1/2. Then RH for ζ_K is equivalent to positive semidefiniteness of every leading matrix
\[
      M_{ij}=\frac{G_K(z_i)+G_K(z_j)}{z_i+z_j}.
\]
In fact on RH every such finite matrix is positive definite. This is a single countable sampler, away from the critical line and wholly in the region of absolute Euler convergence. It needs no conductor bias or smoothing cutoff in real X.

For real s>1 the arithmetic entry is exactly
\[
 G_K(s-1/2)=\frac1s+\frac1{s-1}+\frac12\log D
 +\frac{r_1}2\bigl[\psi(s/2)-\log\pi\bigr]+r_2\bigl[\psi(s)-\log(2\pi)\bigr]
 -\sum_{\mathfrak p}\frac{\log N\mathfrak p}{(N\mathfrak p)^s-1}.
\]
For q prime and K=Q(ζ_q), an unramified p≠q contributes (q−1)log p/(p^(f s)−1) to the last sum, where f=ord_q(p). The ramified q contributes log q/(q^s−1). Thus the multiplication clock tells exactly which prime row to use: the entire input consists of ordinary primes, their modular orders, and explicit archimedean terms. All characters of modulus q are tested together by Dedekind factorization. For general fields the arithmetic input is residue degrees.

## Proof in both directions

The completed function centered at 1/2 is even and of order one. Pairing its zeros as ±w gives a convergent paired product because Σ|w|^(−2)<∞; the possible linear exponential factor vanishes by evenness. A zero at w=0 is counted by its multiplicity. Under RH all w=iγ, and logarithmic differentiation gives paired sums of 1/(z−iγ), together with the central terms. Consequently
\[
 M_{ij}=\sum_{\rho=1/2+i\gamma}
       \frac1{(z_i-i\gamma)(z_j+i\gamma)}
\]
with multiplicities. This sum converges absolutely. It is a Gram matrix. It is strictly positive since a nonzero rational function Σ a_j/(z_j−it) cannot vanish on the infinitely many distinct ordinates of ζ_K. Each column in this Gram description keeps the phase of one ordinate across all observers, not just absolute magnitudes.

For the converse use the [Nevanlinna–Pick interpolation theorem](https://www.math.wustl.edu/~mccarthy/public_papers/KernelsandPick.pdf) in its positive-real half-plane form. Positive semidefiniteness gives for each finite prefix an interpolant holomorphic on Re z>0 with nonnegative real part. Cayley-transform to the disk and use Montel's theorem along a diagonal subsequence; this gives one interpolant H for all samples. The inverse Cayley transform is valid because the disk function cannot be the constant boundary value 1 while matching any sampled value obtained from finite G_K.

It remains to show that interpolation at the chosen integers determines the function, despite their accumulation only at infinity. On Re s≥10 the actual G_K also has positive real part, *unconditionally*: Re ψ(a+ib)≥ψ(a) by the defining sum, so each degree contributes >0.17 from the gamma derivatives at these real parts; the rational terms and log D are nonnegative; the absolute prime sum is bounded by d Σ_{n≥2}log n/n^10<0.002d. Restrict the Cayley transforms of H and G_K to Re z>9 (shift the boundary if desired; Re s≥10 holds on Re z≥9.5, and use Re z>9.5 for this proof, dropping a possible s=10 boundary node). Their difference is bounded analytic. Its zeros at the remaining samples violate the Blaschke condition for a nonzero bounded analytic function, since the real samples have divergent Σ1/s_j. Thus the functions agree on that right-hand half-plane. Meromorphic continuation then shows G_K equals the holomorphic H on Re z>0, where it cannot have any poles. Every off-line zero to the right would supply a pole with positive multiplicity and no cancellation. Symmetry supplies the other half. The same proof would work with an accumulating sequence inside the Euler-product domain, using just the identity theorem; the Blaschke step is what makes integer sampling sufficient.

## What can be certified with finite primes

At a fixed real s≥10 the discarded contribution from p>Y is at most
\[
 \frac{d}{1-2^{-s}}\,
 Y^{1-s}\left(\frac{\log Y}{s-1}+\frac1{(s-1)^2}\right)
\]
for integer Y≥2, by the integral bound for the decreasing tail. To obtain the local inequality, sum the residue degrees of the prime ideals over each p and use their total ≤d. A negative eigenvalue of any M has a rational witness vector after perturbation. Its quadratic form then has finite precision requirements, and the tail bound allows a certified negative witness using only finite primes and certified archimedean constants. Conversely the observed positive definiteness of a finite batch never proves the conjecture.

## Why checking every pair is still not the whole relation

For positive x,y and positive readings a,b, the 2×2 Pick test is exactly |log(a/b)|≤|log(x/y)|. But take x=(1,2,4) and readings (1,1.9,1). All three 2×2 tests pass strictly. Multiplying the whole Pick matrix by 300 gives rows (300,290,120),(290,285,145),(120,145,75), whose determinant is −214500. The matrix proof needs the complete jointly realizable Gram relation, not merely compatible edges. The sample is synthetic, not a counterexample using actual prime data.

Replay computes six-point matrices numerically for Q and six prime cyclotomic conductors and checks the exact pairwise counterexample. The numerical pivots illustrate the test only; they are not an interval proof of its finite batches and are not used in the theorem.
