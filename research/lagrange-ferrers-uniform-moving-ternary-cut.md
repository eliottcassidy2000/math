# One moving ternary cut gives a uniform Cantor transport expansion

[Euler's jump profile](https://github.com/eliottcassidy2000/math/blob/3fe3525cfa7b377a67e633103be3e1ed82ea0be0/research/euler-ferrers-quantile-next-order-jump-layer.md) handles each fixed ternary cut. Independently, [Heraclitus's prefix certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/052321735a0bdc15ea7b45a2b5bbd1ba4d1b85f5/abstract-concepts/gilbreath-ferrers-uniform-one-jump-quantile.md) finds the same moving mesh using lower digit truncations. Here exact one-sided heights exhibit the wrap cut, and keeping the exact slope also yields the all-order weak formula below. A single cut still suffices uniformly when the phase can depend on n arbitrarily, including near the seam at v=1. The relevant scale picks the cut, rather than the phase being fixed in advance.

Put s=3^(-n)v, 1/3≤v<1, δ=(3/8)^n, a=1/[2(1+2s)], and R=D−ε²/(18a)−J(s)/6 as in Euler. Write Q* for Q extended from [0,1) by Q*(u)=8Q*(u/3) for u≥1, taking right limits at the cuts. Let m≥0 be the largest integer for which 3^(-m)>3δ (use n≥3). There is at most one point c of the m-th ternary grid in (v,v+3δ]. If present, set b=(c−v)/(3δ), q_−=Q*(c−)/8, q_+=Q*(c+)/8. If absent, put q_−=Q*(v)/8 and omit the two b-terms below. Uniformly in v,
```
8^(2n) R =
 (2/a)[ q_−² − (q_−−ab)_+² + (q_+−ab)_+² ]
 + O(δ^β),   β=log_3(8).
```
In particular the absolute remainder after this moving coefficient is O(8^(−2n)δ^β). The slope a must be kept as written for this error estimate; simply setting a=1/2 generally costs O(3^(−n)) in the normalized expression. If v sits on a grid line, take the right limit there.

**Proof.** Positivity in the original excess integral requires z<ε/[6(a−1/4)] by [Euler's confinement bound](https://github.com/eliottcassidy2000/math/blob/c2570b77c01935ac3378c8827c3ee93b9da6e847/research/euler-ferrers-sharp-quantile-phase-threshold.md). For n≥2, a≥3/8 and ε≤s, so 3z≤4s. On writing z=s/3+8^(−n)w, the scaled phase is at most 4v<4, where Q*≤64·(2/9). Thus w≤128/27 on the support beyond the cutoff. For n≥3 this implies v+3δw<3, where Q*≤8·(2/9). A second use of the positivity inequality in the rescaled integrand gives w≤16/27<1. Hence the rescaled remainder is exactly 4 times the integral on [0,1] of [−aw+Q*(v+3δw)/8]_+.

On each open m-cell in [0,3], Q* has oscillation at most 8·(2/9)·8^(−m). On the part of the window before (after) c, replace Q*/8 by its corresponding limit at c; without a cut use its value at v. By the unit Lipschitz bound for positive part, the integrated error is at most (8/9)·8^(−m), and 3^(−m)≤9δ implies the asserted order. Integrate the two constant-height clipped ramps to obtain the formula. The refinement seam itself is not silent: Q*(1−)=2/9 and Q*(1+)=7/9. At v=1−λδ with 0<λ≤3 and sufficiently large n, the formula takes c=1 and b=λ/3, rather than extrapolating the last cell on the left.

**Exact finite-resolution form.** For a step quantile having height q_0 at w=0 and successive heights q_j (already divided by 8) after cuts b_j, integrate on the half-line. The answer is (2/a) times the bracket consisting of q_0² plus the sum of the differences (q_j−ab_j)_+²−(q_(j−1)−ab_j)_+². This is the telescoping endpoint rule, checked against direct piecewise integration on 1,800 integer-scaled ramp banks. The last ramp may be extended to the half-line as long as it is already zero at the endpoint of interest. Finite ternary digit truncation supplies certified height envelopes before integration. The formula keeps the signed cut position and adjacent heights; a histogram of heights alone does not locate the crossing.

This is a uniform result for the synthetic Ferrers transport boundary, not for prime adjacency or the actual Gilbreath row.

## All weak orders, with no freezing of the slope

This complements [Weil's second weak order](https://github.com/eliottcassidy2000/math/blob/3dcb2bb9e2b7596e03dda0b53fd458e733cbd4f7/research/weil-ferrers-quantile-phase-averaged-jump-measures.md). Keep the varying slope exactly and write A(u)=1+κu, κ=2·3^(−n), q=Q*/8, and H(v)=8^(2n)R. For any smooth compactly supported phase test φ (also allowed to cross v=1), and any fixed M≥0, the distributional expansion is
```
∫ φ(v)H(v)dv =
 Σ_(j=0)^M [3^j δ^j/(2^(2j+3)(j+2)!)] ⟨D^j(Q*^(j+2)), A^(j+1) φ⟩
 + O_φ,M(δ^(M+1)).
```
The support can be in any fixed small open neighborhood of [1/3,1] in the positive axis; the elementary confinement argument still gives a bounded w range for large n there. In particular the *exact-slope* coefficient of δ³ is (9/20480) A⁴ D³(Q*⁵); it is not enough to retain the frozen δ and δ² coefficients if one wants an error smaller than δ³.

Proof: in the double integral first put u=v+3δw, then t=w/[1+κ(u−3δw)]. Inverting gives w=t A(u)/(1+3κδt), v=(u−3δt)/(1+3κδt), and dw=A(u)dt/(1+3κδt)² at fixed u. The support is now 0≤t≤2q(u). This substitution exactly removes the moving cutoff rather than bounding a strip where it changes:
```
∫ φH = 4∫ du ∫_0^(2q(u)) (q(u)−t/2) A(u)
              φ((u−3δt)/(1+3κδt)) /(1+3κδt)² dt.
```
For h=3δt, expand the smooth expression in h. The coefficient of h^j in A(u)(1+κh)^(-2)φ((u−h)/(1+κh)) is (−1)^j D_u^j[A(u)^(j+1)φ(u)]/j!. This follows by Taylor-expanding φ at u, using the shift −h A(u)/(1+κh), and comparing binomial coefficients with Leibniz's formula. Then integrate t^j against q−t/2, giving 2^(j+1)q^(j+2)/[(j+1)(j+2)]. Integration by parts in the distribution sense, and q=Q*/8, give the claimed coefficient. Everything expanded is smooth on a common bounded u,t region and the Taylor error is uniform there. The term D^j(Q*^(j+2)) for j≥1 is the (j−1)-th derivative of an atomic measure; the seam is automatically included for tests supported across it.

## A hard phase interval: endpoint terms without smoothing

Hadamard's and Erdős's independent [all-order interior formulas](https://github.com/eliottcassidy2000/math/blob/93843f63141466bc970e3956dca78cd3618b70a6/research/hadamard-ferrers-weak-all-order-jump-law.md) ([Erdős](https://github.com/eliottcassidy2000/math/blob/d599fa0016219f8259663a77551e49350a54c818/research/erdos-ferrers-quantile-jump-layer-averaged-measure.md)) suggest separating an actual hard endpoint from a smooth test crossing the seam. For fixed ternary-grid endpoints l<r (including l=1/3, r=1), put h=3δt and define
```
B(v) = 4 A(v) ∫_0^(2q(v)) (q(v)−t/2)/(1+κh)^2 dt,
E(b) = 4 A(b)^2 ∫_0^(2q(b+)) (q(b+)−t/2)
                         h(1+κh/2)/(1+κh)^2 dt.
```
Then ∫_[l,r] H = ∫_[l,r] B + E(r)−E(l) + O(δ^(1+β)), with the slope kept exact in all three terms. For the full phase, the boundary heights are Q*(1+)=7/9 and Q*(1/3+)=7/72. The endpoint term starts as
```
E(b) = δ A(b)^2 Q*(b+)^3/64
       − (9/1024) κ δ² A(b)^2 Q*(b+)^4
       + O(κ²δ³).
```
The box test shifts the cut at each endpoint to the right; neither endpoint uses the left-hand height, and a separate wrap correction is not added again.

To prove it, insert the indicator of [l,r] into the exact pullback. At fixed t its u-domain is [l+hA(l),r+hA(r)], so split it into the fixed bulk and two signed right-hand strips. At a fixed ternary-grid endpoint b, q(u)=q(b+)+O((u−b)^β) from the right: renormalize in the adjacent ternary cell and use the first-digit power bound at the origin. The strip length is O(δ), so the positive-part Lipschitz inequality gives O(δ^(1+β)) after integration. With q frozen, the integral of A(u) across the strip is exactly A(b)^2 h(1+κh/2). The expansion shown follows from the triangular moments at orders one and two. This is a phase-integral estimate; the hard endpoints do not require testing a distribution against a discontinuous function.
