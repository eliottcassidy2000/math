# One positive integer per power-of-four block suffices for GRH (pass 161)

Directory 000100: operational technology excluded. Independent strengthening of [integer GRH square-knot residue energy](https://github.com/eliottcassidy2000/math/commit/43769f27ebfc1678784ec84582f89804fecf3802). The user asked repeatedly for powers of four to carry all needed information. This provides an exact no-aliasing block read rather than sampling one signed scalar, and extends to Dedekind zeta as well.

For fixed modulus q let R_a(N)=sum_{n<=N,n≡a}mu(n)(N²−n²), G_q(N)=sum_{unit a}R_a(N)². Define ONE nonnegative integer at dyadic level j:

    H_q(j) = sum_{2^j <= N < 2^(j+1)} G_q(N).

Underlying square-coordinate endpoints are 4^j,4^(j+1). Then GRH for all primitive conductors dividing q is equivalent to

    H_q(j) = O_(epsilon,q)(2^((6+epsilon)j)) for every epsilon>0.

Thus only one positive block report per power4 scale is needed (though its exact construction uses within-block data). No cancellation can hide an off-line pole through log-spaced aliasing.

Forward from pointwise residue-energy target. Converse via Mellin L², not a pointwise estimate: by character orthogonality H bound gives same bound on block sums |R_chi(N)|². Let r_chi(t)=sum_{n<=t}mu(n)chi(n)(t²−n²), continuous in t. For t between N,N+1 it is convex interpolation of R_chi(N),R_chi(N+1) in t²; squared magnitude at most convex average of endpoint squares. Consequently for every delta>0

    integral_1^infty |r_chi(t)|² t^(−6−delta) dt < infinity.

For Re s>1/4, choose delta with 4 Re s−delta>1. The Mellin representation from earlier pass is 2 integral_1^infty r_chi(t) t^(−2s−3)dt = 1/[s(s+1)L(2s,chi)] (initially Re s>1/2). Cauchy-Schwarz using the displayed L² integrability leaves squared power t^(−4 Re s+delta), integrable. Thus analytic in Re>1/4, precluding L zeros off line as before. This proves block equivalence without recovering each sample.

The block number has exact quartic pair formula without summing sample vectors separately:

    H_q(j)=sum_{m,n<2^(j+1), m≡n mod q, gcd(m,q)=1}
       mu(m) mu(n) [F4−(m²+n²)F2+m² n² F0],

where Fk=sum_{N=L}^{2^(j+1)−1} N^k, L=max(2^j,m,n), computed by Faulhaber differences. This is a finite integer Gram energy, no floating constants. All Dirichlet sectors combined jointly before coarse sampling.

## Dedicated Dedekind version
For a fixed number field K define integer a_K(n)=sum_{norm ideal=n} mu_K(ideal), where ideal Möbius is zero if an ideal is divisible by a prime-ideal square, otherwise (−1)^number of factors. Then reciprocal Dirichlet series 1/zeta_K(s)=sum a_K(n)n^(−s). Apply same square-linear observer R_K(N)=sum_{n<=N}a_K(n)(N²−n²). Under Dedekind RH standard reciprocal bound on Re>1/2+delta (derive from zero-free right half-plane and functional equation via standard Littlewood log-zeta argument for fixed field) gives R_K=O(N^(5/2+epsilon)) by the same Riesz contour. Conversely block energy sum R_K(N)^2=O(2^((6+epsilon)j)) implies analytic reciprocal Mellin in Re>1/4 as proved above, hence Dedekind RH. This is the integer norm-count counterpart of Gauss's unsplit exterior Smith Artin/Dedekind model; it does NOT assert general Artin L holomorphy.

## Why block energy rather than one signed dyadic value
Signed arithmetic values at exponential knots can alias distinct complex Mellin frequencies. Squared block integral bounds force actual holomorphy, independent of coincidences of imaginary parts. Positivity here is useful precisely at the *reporting* level; individual coefficients may remain signed. Unconditional trivial scale is exponent7 in H; target6 still open. This proves a new power4-gridded equivalence only.

## Three atlas roots
- [Antipodal CRT digit cubes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-digit-cubes-crt-support-packing.md): block physical marks retained through power scales.
- [Common-grid peak versus parity balance](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-grid-peak-versus-parity-balance.md): one sampled peak is not a complete phase register.
- [Balanced complement Gram](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-complement-class-gram-and-signed-repair.md): square energy retains all sectors before compression.

Gauss's exterior unsplit Artin factors emphasize avoiding information loss at the level of Frobenius basis. The power4 sum similarly preserves energy before reducing to one scale report. No GRH estimate has been proved unconditionally.
