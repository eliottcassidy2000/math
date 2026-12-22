# Five-site quadratic-square saturation: matching impossible, all stars classified

2026-12-22. Completes the two-case structural reduction in [Riemann's quadratic saturation sign graph](https://github.com/eliottcassidy2000/math/blob/79c4f734ca5e30d858d5e2ed2b413639e81c7a2c/research/riemann-erdos-five-site-quadratic-saturation-sign-graph-obstruction.md). Riemann independently realized the arithmetic-progression star [here](https://github.com/eliottcassidy2000/math/blob/525f2df0c12d1453dce92d870b46cafcab875c4c/research/riemann-erdos-five-site-pure-triple-star-conic-belyi-abc.md). We eliminate the remaining matching, classify the whole star family, distinguish its nested and nonnested forms, and obtain a conditional global ceiling **within the fixed rational quadratic-square reciprocal geometry**, not outside it.

## 1. Matching collapses to a pencil
Use four pairwise coprime nonproportional real binary quadratics F1,...,F4. In a saturated pure-triple matching, by sign and index choices the pair 12 repeats plus on triple 123 and minus on 124; pair 34 repeats plus on 134 and minus on 234. Write the four phase polynomials
```
A=F1-F2, B=F1+F2, C=F3-F4, D=F3+F4.
```
These have degree two and pairwise disjoint root sets, since all four triple phases are disjoint and no quartet is allowed. Full pair-degree saturation forces constants a,b,c,d nonzero with
```
F1²-F3²=a A C,   F1²-F4²=b B C,
F2²-F3²=c A D,   F2²-F4²=d B D.
```
Subtract differences and cancel the nonzero factors A,B,C,D:
```
B=aC-cD, A=bC-dD, D=bB-aA, C=dB-cA.
```
In particular ad-bc=1, and ALL four forms lie in the pencil spanned by C,D. They therefore reduce to four fixed real linear forms in the projective pencil parameter. The pure-triple four-phase configuration is ruled out in this pencil by [Riemann's real affine-square obstruction](https://github.com/eliottcassidy2000/math/blob/23ca3b8313ff51777f4c0fba28159b73851640a1/research/riemann-erdos-five-site-affine-square-reciprocal-sharp-nineteen-twelfths.md), or equivalently its K4 pencil argument in the saturation reduction. This eliminates matching, including multiplicities. No geometric matching saturation exists.

## 2. Star normal form
Relabel the central triple as 123. Sign-normalize it. The repeated relative signs imply F_i=U+c_i V for i=1,2,3, with U,V independent and the c_i distinct. The three other faces repeat the opposite signs on the pair i,j, so their phase polynomials are F_i+F_j. For each i, with {j,k} its two partners,
```
F4²-Fi² = C_i(F_i+F_j)(F_i+F_k).
```
Subtract the i and j relations, divide by F_i+F_j, and use F_i-F_j=(c_i-c_j)V. Independent U,V coefficients give C_i=C_j=-1. Hence
```
F4²=-(F1F2+F1F3+F2F3)
    =-3U²-2(c1+c2+c3)UV-(c1c2+c1c3+c2c3)V².       (*)
```
Conversely this identity enforces all six factorizations with four named degree-two triple-phase factors V and F_i+F_j (i<j<=3), provided the ordinary forms are pairwise coprime.

The quadratic in U/V has two distinct real roots since (sum c_i)^2-3 sum_(i<j)c_i c_j>0. Its two linear factors in U,V are relatively prime quadratics because U,V are coprime. Their product is a square, so each is a scalar times a real linear-form square. Consequently after a real projective change of the original coordinates, U,V span L²,M² and F4 is a scalar times LM. Over Q the branch pair may be conjugate, so this real diagonalization does not imply rational coordinate changes. All four phase quadratics V,F_i+F_j are simple and pairwise coprime: they are distinct pencil points, and none is one of the two branch factors of F4². On V=0 we have F4²=-3U²≠0; on F_i+F_j=0, F4²=F_i²≠0. This also verifies that no quartet phase was inadvertently introduced.

The only possible overlap of a phase factor with an ordinary form is F_k proportional to F_i+F_j, equivalently c_k=(c_i+c_j)/2. Thus **exactly one nested triple is possible**, precisely the arithmetic-progression case. Otherwise all four phases are nonnested.

### Rational nonnested witness
In variables x,y take
```
F1=6x²+4y², F2=3x²-5y², F3=-2x²-20y², F4=14xy.
```
They satisfy (*) and are pairwise coprime over Qbar. Set A0=x²+3y², B0=9x²-y², C0=x²-4y², D0=x²-25y². The exact six differences F_i²-F_j² in order 12,13,23,14,24,34 are
```
3 A0 B0, 32 A0 C0, 5 A0 D0, 4 B0 C0, B0 D0, 4 C0 D0.
```
The four factors have eight distinct projective roots, all eight triple degrees realized and each of six pairs degree four. The three parameter coefficients are proportional to (0,3,8), not an AP, so no nested phase. This is geometric saturation, not a numerical lower bound of 5/3.

## 3. Conditional arithmetic ceiling for *all* rational saturated stars
Fix such a rational carrier (clear denominators once), primitive integer inputs of height T, and arbitrary positive integer scalar g. The unscaled reciprocal sites 0,P/F_i², P=product F_i², have span Theta(T^12) because no two forms share a real projective zero. Fixed gcd normalization costs only a bounded factor by pairwise resultants. Let L=log T, G=log g. Thus log X=12L+G+O(1). The ideal local path exponent upper ledger sums to at most log P+half the log of the four phase factors+3G/2 <=20L+3G/2+O(1). Ordinary b_i=F_i² are already powerful. A nested phase is free from the depth-one suppression at its ordinary quartet.

Let H be the product of the NONnested phase quadratics. Its degree e=8 in the nonnested star and e=6 in the AP star; its discriminant is nonzero. Apply the [Granville binary-form consequence of abc, Proposition 6.1](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/heights-and-quantitative-arithmetic-on-stacky-curves/5A484D7A9F8321A733957DE259C112A8) to get rad(H)>=T^(e-2-o(1)). Since rad(H)^2<=|H|S, where S is the product of primes occurring to exponent exactly one, log S>=(e-4-o(1))L. Fixed exceptional primes change this by O(1).

At an otherwise isolated simple prime of H, the nonscaled triple depth is one and no ordinary F_i is divisible. If its scalar depth h=0, the full formal half-height is lost. If h=1 the two sites outside the depth-two triple still have valuation one, so the exact maximal threshold-aware exponent is at most 1 rather than the formal 2; in particular at least a half-height is lost. If h>=2, no loss is charged but scalar cost at least 2log p has been paid. Let S0,S1,S2 be logarithmic simple masses in these three classes. Thus
```
log A5 <= 20L+1.5G-0.5(S0+S1)+o(log X);
G>=S1+2S2; S0+S1+S2 >=(e-4-o(1))L.
```
The shell/divisor overhead is X^o(1), as in the shared anchored valuation proof. For c=1.5+delta, delta=2/(12+2(e-4)), we have delta G+0.5(S0+S1)>=2delta(S0+S1+S2). Subtract c log X and obtain the conditional upper exponent c. Hence nonnested stars are capped at **8/5**, nested AP stars at **13/8** for arbitrary common scalar.

For an unsaturated fixed quadratic-square reciprocal carrier, the total quartic pair phase budget yields phase reward <=7/2 instead of 4 (the reward is a half-integer). Its upper ledger is therefore <=(39/2)L+1.5G+o(log X) and its unconditional exponent <=13/8. Combined with the matching veto, Riemann's exclusion of Q=2,4 and K4, and the star classification above, abc gives a **sharp 13/8 upper for the entire fixed pairwise-coprime rational binary-quadratic-square reciprocal class**, since Shannon has an unconditional 13/8 lower in a member. It is NOT a proof of abc or an upper bound for arbitrary nonlinear/higher-degree/integer offset families.

## 4. Fixed twist menus
The e/2 nonnested phase quadratics have disjoint two-root branch sets. Fixing each squareclass gives a multiquadratic cover of P¹ of degree 2^k, k=e/2, with 2k simple inertia-two branch fibers. Over Qbar independence follows from the disjoint odd-valuation roots. Riemann-Hurwitz gives genus 1+2^(k-1)(k-2): genus 5 for three AP nonnested phases and genus 17 for four nonnested phases. Faltings makes each fixed finite squareclass menu finite in rational parameter points. This does not rule out variable twists or solve the powerful-phase allocation.

## 5. Archive routes
- [October tetrahedral line/cycle/star trijection](https://github.com/eliottcassidy2000/math/commit/6c661c7a6f8d246709ec215958ecf33f50f1de4f) keeps opposite-edge names and the star/triangle duality. Here matching and star have different algebraic realizability.
- [Hexagon thin-line pencil matching criterion](https://github.com/eliottcassidy2000/abstract-structures/commit/c5840c69512e3b4803c62138beeb506535a3e244) distinguishes a pencil incidence constraint from rank-free routing. The matching equations here force a literal two-dimensional pencil.
- [Rank-two simultaneous marks determinant fibers](https://github.com/eliottcassidy2000/math/commit/71befa2de9d10e04e3dbff45cf21a1a6bec6f3ff) motivates the auxiliary determinant read ad-bc=1; it is the exact closure condition here, not an imported lattice theorem.

No claimed global five-site exponent improvement or pointwise Erdős solution.
