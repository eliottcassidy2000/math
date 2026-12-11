# The shared-prime Gaussian window extends exactly to subquadratic depth

2026-12-11 · Fermat S353, following Euler's fixed-L prefactor, Weil's fixed-alphabet asymmetric window, and the [quadratic staircase](fermat_erdos52_shared_support_quadratic_staircase_20261211.md). This is the abstract product multiplicity in the shared-support approach to [Erdős #52](https://conjectures.io/problems/erdos52-erdos-52), not a proof of the conjecture.

Let P_r,L(t) count the weighted splits of t primes into two supports of size at most r, with L≥1 choices for each shared prime. Set x=1/(1+√(1+L)), μ=1−x, and t₀=r/μ. For **any** sequence L=o(r²), including fixed L, uniformly over integers r≤t≤2r,

    2π r x μ √(1−2x) · x^(2r) · P_r,L(t)
      = (t₀/t) exp[−(tμ−r)²/(t x(1−2x))] + o(1).

The maximum is consequently asymptotic to x^(−2r)/(2π r x μ √(1−2x)), and every maximizing t satisfies t=t₀+o(√(r x)). The Gaussian width is w_r=√[t₀ x(1−2x)]/μ: at t=t₀+z w_r+o(w_r), the ratio to the maximum tends to exp(−z²). In particular if L→∞ but L=o(r²), its width is asymptotic to √r L^(−1/4), and the prefactor is √L/(2πr). The width diverges throughout this range, becoming an order-one prime count when L reaches r². It is at this scale, not at a large but fixed L, that the discrete staircase replaces the Gaussian.

## A uniform Fourier inversion

Tilt the three categories left-only, right-only and shared to probabilities x,x,1−2x. The identity Lx²=1−2x makes each configuration's tilted weight equal to its original weight times x^(sum of the two supports). For the counts (A,B) of the two exclusive categories, with m=t−r, the exact formula is

    x^(2r) P_r,L(t) = ∑_{i,j≥0} x^(i+j) Pr(A=m+i, B=m+j).

The characteristic function of one exclusive-count step is φ(u,v)=1−2x+x exp(iu)+x exp(iv). For x∈(0,1/(1+√2)], its squared modulus obeys

    |φ(u,v)|² ≤ 1−4x(1−2x)[sin²(u/2)+sin²(v/2)].

This follows by expanding the three pair contributions, dropping only the nonnegative pair between the two exclusive atoms. On the Fourier fundamental square and after scaling by √(tx), this bounds the tth power by an integrable Gaussian independent of t,x. The centered covariance is Σ=x I−x² 11ᵀ, whose eigenvalues divided by x are 1 and 1−2x, uniformly positive. For bounded scaled frequency ω, the log characteristic function after centering has quadratic term −ωᵀ(Σ/x)ω/2 in the tth power and error O(|ω|³/√(tx)); the unscaled cubic remainder is O(x|(u,v)|³) by Taylor expansion of φ and log near zero. The condition r x→∞, equivalent to L=o(r²), gives a uniform o(1) error for all t in the asserted range. Dominated convergence in Fourier inversion, first on a fixed ball and then on its complement, proves uniformly in both lattice addresses

    Pr((A,B)=k)
      = [2π t x √(1−2x)]^(-1)
        exp[−(k−tx1)ᵀΣ⁻¹(k−tx1)/(2t)] + o(1/(tx)).

## Weighted support deficits and the maximum

For each fixed bound on i,j, replacing k=(m+i,m+j) by (m,m) alters the exponential by o(1) uniformly: Gaussian densities in scaled coordinates have bounded derivatives and the displacement is O(1/√(tx)). The tail over large i or j is uniformly negligible after multiplying by tx, by the local upper bound and the geometric majorant x≤1/(1+√2). The remaining total weight is μ^(−2). On the diagonal the covariance eigenvalue is x(1−2x); m−tx=tμ−r. Substitution gives the displayed uniform profile. In the central window the normalized weighted deficits therefore approach two independent geometric laws with current parameter x (probabilities μ x^i). In particular both deficits vanish in probability as L→∞.

For t<r, P=(L+2)^t is increasing, so it cannot beat t=r. At the nearest integer to t₀ the normalized count tends to 1. Any optimizing sequence must have t/t₀→1 (otherwise the exponent tends to −∞), and then the profile forces (t−t₀)/w_r→0. This argument does not interchange the limits r and L. As a finite check, direct tilted multinomial sums were evaluated at r=400,1600,6400,25600, with L=floor(r^α) for α=1/2,1,3/2 and offsets near z=−2,−1,0,1,2. The slower approach near the quadratic end reflects the shrinking number of excess primes in a Gaussian-width interval.

A natural separate boundary is unequal budgets with a fixed ratio different from one: one tilted exclusive category may become rare before the other. The theorem above does not assert a uniform two-dimensional Gaussian beyond the symmetric range.
