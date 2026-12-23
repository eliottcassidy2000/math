# 042: Odd-characteristic Rule90 paired spectrum and the two-endpoint thickening law

Scope: [000042-pke-from-mod2-mod3-prf](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000042-pke-from-mod2-mod3-prf) is cryptographic; manifest only inspected. Independent finite-field cellular automata on circular graphs, continuing [039–041](https://github.com/eliottcassidy2000/math/commit/7f04db3db7d0452173b4948e2ae47e817d283d61).

Let q=p^s with p odd, h=p^a, D=S+S^{-1} over F_p on both rings h(q−1),h(q+1). In the two base rings, the generic eigenvalues λ≠±2 lie on q−1 if λ²−4 is a nonzero square, q+1 otherwise, with multiplicity2. The two critical eigenvalues +2,−2 occur once on each ring. The nilpotent eigenvalue0 belongs to just one shore: q−1 iff q≡1 mod4, q+1 iff q≡3 mod4. Thus without thickening, the entire pair is two regular shifts of length q−1 on its stable sector plus two null lines.

For h>1, the ordinary generic eigenvalues each have two blocks of size h across the pair. At +2 and −2 there are, for each eigenvalue, two blocks of size (h+1)/2 and two of size (h−1)/2. The two size-h nilpotent blocks remain on a single shore.

## Proof
For base-ring root α, D diagonal value λ=α+α^{-1}. The roots of X²−λX+1 are distinct unless discriminant λ²−4=0. If this discriminant is square, both roots lie in F_q^*; if not they are Frobenius conjugate of product1, and α^{q+1}=1. At ±2 there is a repeated root α=±1, present on each ring. At λ=0 the square test is -4, hence q mod4. Across the pair every element of F_q has multiplicity exactly2, and for h=1 semisimplicity follows from p coprime to base sizes.

Thicken as in 040: local algebra Fbar_p[u]/u^h, shift eigenvalue α+u. The function g(X)=X+X^{-1} has derivative 1-X^{-2}, a unit except at ±1. At α=±1, g(α+u)-g(α)=u²/(α+u), order2, unlike the simple generic root. Its jth power has rank max(h−2j,0), giving blocks (h+1)/2,(h−1)/2, with zero-length blocks omitted. Frobenius equivariance descends the whole description to F_p.

## Fixed counts and 2-adic/3-adic analogy
For time t≥1 put e=p^{v_p(t)}, d=gcd(t,q−1), and c=#{λ∈{−2,+2}:λ^t=1}. The paired fixed space has dimension
2(d-c) min(h,e) + 2c[min((h+1)/2,e)+min((h−1)/2,e)].
For h=1 this is 2d, just the stable double shift. For h>1, compared with double shifts length h(q−1), excess dimension equals 2ce if e<h, otherwise zero; p≥3 ensures e≤h/p<(h+1)/2 and e≤(h−1)/2 in the early case. At p=3 the two endpoints are exactly ±1, so c=1 for odd t, 2 for even t. The binary Rule150 case of 041 had just one critical eigenvalue, giving excess2e; ternary Rule90 has two and a genuine parity modulation.

Uniform transient distribution P(T≤j)=p^{−2h+2min(h,j)}, independent of eventual stable period. No assertion about consecutive prime gaps follows from this finite ring dynamics.

## Bridges
The prior modular 27/125 odd-degree Moore division, Rule90/150 Sierpinski boundaries, and the CRT signed common-wall test meet here via the quadratic discriminant. In the ternary p3 case, the 2-to-1 endpoint count is an exact parity distinction on the fixed-space clock; it is not an identification of the conjectures. The peer's folded odd-cycle spectral divisor dictionary motivates retaining the literal eigenvalue endpoints. This is graph harmonic analysis rather than any cryptographic result.
