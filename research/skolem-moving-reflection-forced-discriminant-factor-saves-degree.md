# Moving reflection improves on the 2DE guard, not just matches it

Start with the [moving reflection](https://github.com/eliottcassidy2000/math/blob/798844136804f548ecaad488981bc0e3cc0c6675/research/skolem-moving-rational-reflection-same-polynomial-degree-bound.md) and [Noether's independent construction](https://github.com/eliottcassidy2000/math/blob/39582a660910dd076bce93cfd21f55f999bdb22f/research/skolem-moving-reflection-polynomial-cutoff-guard.md). Collect the original Laurent harmonics by common spacing, with degrees m_j= j/g, maximal harmonic D and maximal coefficient X-degree E.

Write the reduced reflection ratio as R=lambda·conj(b)/b with b monic, ell=deg b and lambda·conj(lambda)=1. This follows by comparing reduced parts in R·conj(R)=1. Since b and conj(b) are coprime, b has no real root. The relation c_{−j}/c_j=R^{m_j} forces b^{m_j} to divide c_j in K[X]. Put h_j=c_j/b^{m_j} and Delta=lambda b·conj(b).

Define C_0=1, C_1=t, C_{m+1}=2t C_m−Delta C_{m−1}, so C_m=Delta^{m/2}T_m(t/sqrt(Delta)). Then Q=c_0−Y+2 sum h_j C_{m_j}(t,Delta) lies in K[X,t,Y], with P(u)=Q(sqrt(Delta)u). The original minimum is attained on the segment sqrt(Delta)·[-1,1]. Use J=Res_t(t²−Delta,Q)disc_t(Q), retaining endpoint and interior critical values. The earlier unit-interval guard satisfies
`H=Delta^{D(D−1)/2} J`.
The resultant equals the same endpoint product. The degree-D discriminant under t=sqrt(Delta)u gains (sqrt(Delta))^{D(D−1)}, as follows by tracking the leading coefficient and root differences. The removed factor is independent of Y and never vanishes for real X, so removing it preserves every real cutoff root after the persistent Y-factor is divided out. Multiplying J by the constant lambda^{D(D−1)/2} restores reality of coefficients under the embedding if wanted.

Thus the sharper bound is **deg_X J ≤ 2DE−ell D(D−1)**. The reduction is strict for D≥2 and nonconstant reflection ratio. The high harmonics also show E≥D ell. This is a universal factor of the unit-interval guard in this class, not an assumption about its factors in any one example.

For c_1=X+i and c_2=(X+i)^2, with conjugate opposite harmonics, take S=X²+1, b=X+i, Delta=S and D=E=2. Then Q=4t²+2t−2S−Y. The smaller guard is [(2S−Y)²−4S]·4(1+8S+4Y), of X-degree 6 instead of 8. It attains the sharper bound for this full guard. This calculation concerns the rank-one cutoff, not arbitrary Skolem recurrences.
