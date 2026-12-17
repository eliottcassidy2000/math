# A parameter-dependent reflection keeps the degree-2DE Skolem guard

The [fixed hidden reflection](https://github.com/eliottcassidy2000/math/blob/61f19d0f5257bf2dbf755977c35223ecfbdd51c0/research/skolem-rank-one-hidden-reflection-guard-descends.md) uses constant opposite-harmonic ratios. The ratios need not be constant. If they are powers of one **rational-function** ratio, a moving reflection yields the same polynomial guard over the original coefficient field, with the same degree bound. The key is to square each moving folded coefficient separately *before* estimating degree or poles.

## Test and exact fold

Let K be the conjugation-stable coefficient field, with the chosen embedding in C. Let F(X,w)=sum c_j(X) w^j with c_{−j}=conj(c_j), where conjugation fixes X, and all c_j have X-degree at most E. Use the positive nonzero harmonic set J, g=gcd(J), m_j=j/g, D=max(m_j). Form r_j=c_{−j}/c_j in K(X), choose integers b_j with sum b_j m_j=1, and set R=prod r_j^{b_j}.

Require the rational-function identities r_j=R^{m_j}; they are checked by clearing denominators. They are necessary even for a pointwise reflection at every real X outside the finitely many coefficient zeros: on such a point Bézout recovers R from the common multiplier. Conversely, adjoining a square root rho of R allows each collected harmonic to be written with real coefficient a_j=c_j rho^{m_j}. On the real axis R has unit modulus and has no poles or zeros after cancellation. Indeed R·conj(R)=1 as a rational identity; a real point has equal valuations on R and its conjugate, hence valuation zero. One may choose the square root locally with unit modulus. The change of circle coordinate is measure-preserving for the minimum, so the minimum is exactly that of
`G(X,u)=c_0(X)+2 sum a_j(X)T_{m_j}(u)`, over −1≤u≤1. The identity extends across coefficient zeros: R is regular there and the corresponding a_j vanish. The two square-root choices simply exchange u and −u.

## Polynomial descent without a degree increase

Set P=G−Y. Its guard H=P(1)P(−1)disc_u(P) descends as a rational function from K(X,rho) to K(X), since changing the sign of rho swaps the endpoints and reflects the polynomial, leaving the discriminant fixed. The additional argument needed for a *moving* reflection is
`a_j^2 = c_j c_{−j}`.
Each a_j is thus integral over K[X] even if the chosen expression for rho has a pole at a nonreal place. The guard is polynomial in the a_j, c_0 and Y. Since K[X,Y] is integrally closed and the guard is in its fraction field, the guard is actually in K[X,Y]. Equivalently this conclusion follows by taking the invariant of the integral quadratic algebra. It also lies in (K intersect R)[X,Y] in the chosen embedding because all the folded coefficients specialize to real values for real X. At any place over X=infinity each a_j has normalized pole order at most E by its squared identity. The two endpoint factors and discriminant have combined coefficient degree 2+(2D−2)=2D, hence deg_X H≤2DE. No denominator clearing, extra norm, or auxiliary growth of E is needed. Here D≥1; the constant-harmonic case has no interior critical point.

## Concrete moving-only example

Use c_1=X+i and c_2=(X+i)^2, with conjugate negative harmonics and c_0=0. The reflection ratio R=(X−i)/(X+i) is not constant. Writing S=X²+1 gives G=4Su²+2sqrt(S)u−2S, with minimum −2S−1/4. The descended guard is
`[(2S−Y)^2−4S] · 4S(1+8S+4Y)`.
It has X-degree 8=2DE, exactly the bound for this full guard. The factor S has no real roots; the boundary factors are retained for comparison with the generic cutoff, even though this particular minimum is always interior.

Sources: [original inversion fold and cutoff accounting](https://github.com/eliottcassidy2000/math/blob/356757a203530e2f253cc3c3342508ab509559a0/research/heraclitus-skolem-even-rank-one-discriminant-half-degree.md); [released Lean propagation passage](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M15772.lean#L193-L263). This is an extension of the rank-one cutoff device, not a new application to arbitrary Skolem recurrences or an extra imported premise.
