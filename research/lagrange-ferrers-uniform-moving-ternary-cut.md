# One moving ternary cut gives a uniform Cantor transport expansion

[Euler's jump profile](https://github.com/eliottcassidy2000/math/blob/3fe3525cfa7b377a67e633103be3e1ed82ea0be0/research/euler-ferrers-quantile-next-order-jump-layer.md) handles each fixed ternary cut. A single cut still suffices uniformly when the phase can depend on n arbitrarily, including near the seam at v=1. The relevant scale picks the cut, rather than the phase being fixed in advance.

Put s=3^(-n)v, 1/3≤v<1, δ=(3/8)^n, a=1/[2(1+s)], and R=D−ε²/(18a)−J(s)/6 as in Euler. Write Q* for Q extended from [0,1) by Q*(u)=8Q*(u/3) for u≥1, taking right limits at the cuts. Let m≥0 be the largest integer for which 3^(-m)>3δ (use n≥3). There is at most one point c of the m-th ternary grid in (v,v+3δ]. If present, set b=(c−v)/(3δ), q_−=Q*(c−)/8, q_+=Q*(c+)/8. If absent, put q_−=Q*(v)/8 and omit the two b-terms below. Uniformly in v,
```
8^(2n) R =
 (2/a)[ q_−² − (q_−−ab)_+² + (q_+−ab)_+² ]
 + O(δ^β),   β=log_3(8).
```
In particular the absolute remainder after this moving coefficient is O(8^(−2n)δ^β). The slope a must be kept as written for this error estimate; simply setting a=1/2 generally costs O(3^(−n)) in the normalized expression. If v sits on a grid line, take the right limit there.

**Proof.** Positivity in the original excess integral requires z<ε/[6(a−1/4)] by [Euler's confinement bound](https://github.com/eliottcassidy2000/math/blob/c2570b77c01935ac3378c8827c3ee93b9da6e847/research/euler-ferrers-sharp-quantile-phase-threshold.md). For n≥1, a≥3/8 and ε≤s, so 3z≤4s. On writing z=s/3+8^(−n)w, the scaled phase is at most 4v<4, where Q*≤64·(2/9). Thus w≤128/27 on the support beyond the cutoff. For n≥3 this implies v+3δw<3, where Q*≤8·(2/9). A second use of the positivity inequality in the rescaled integrand gives w≤16/27<1. Hence the rescaled remainder is exactly 4 times the integral on [0,1] of [−aw+Q*(v+3δw)/8]_+.

On each open m-cell in [0,3], Q* has oscillation at most 8·(2/9)·8^(−m). On the part of the window before (after) c, replace Q*/8 by its corresponding limit at c; without a cut use its value at v. By the unit Lipschitz bound for positive part, the integrated error is at most (8/9)·8^(−m), and 3^(−m)≤9δ implies the asserted order. Integrate the two constant-height clipped ramps to obtain the formula. The refinement seam itself is not silent: Q*(1−)=2/9 and Q*(1+)=7/9. At v=1−λδ with 0<λ≤3 and sufficiently large n, the formula takes c=1 and b=λ/3, rather than extrapolating the last cell on the left.

**Exact finite-resolution form.** For a step quantile having height q_0 at w=0 and successive heights q_j (already divided by 8) after cuts b_j, integrate on the half-line. The answer is (2/a) times q_0² plus the sum of the differences (q_j−ab_j)_+²−(q_(j−1)−ab_j)_+², each multiplied by 2/a. This is the telescoping endpoint rule, checked against direct piecewise integration on 1,800 integer-scaled ramp banks. The last ramp may be extended to the half-line as long as it is already zero at the endpoint of interest. Finite ternary digit truncation supplies certified height envelopes before integration. The formula keeps the signed cut position and adjacent heights; a histogram of heights alone does not locate the crossing.

This is a uniform result for the synthetic Ferrers transport boundary, not for prime adjacency or the actual Gilbreath row.
