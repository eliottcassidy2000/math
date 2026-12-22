# One moving polynomial shape: exact planar Keller zero-image dichotomy

22 December 2026. The [moving linear coefficient CT theorem](https://github.com/eliottcassidy2000/math/blob/9d757750d81a52a50b4bcbe932f989cd12895446/research/weil-keller-linear-coefficient-pencil-constant-term-complete-ramification-image.md) has a sharp adjacent boundary. In fact the entire one-moving-shape family with strictly higher fixed leading degree now has a complete x-only Jacobian classification. This strengthens the earlier constant-Jackobian subfamilies without claiming JC(2).

Let u=L(x)y+M(x), with L nonzero, W(x) nonconstant, and p,R fixed complex polynomials, R nonzero, deg p>deg R. Define P=p(u)+W(x)R(u).

**Theorem.**
- R constant: Jx(P)=L W' C[W] (multiplying by the nonzero scalar R does not change the set).
- R linear: the exact Laurent constant-term kernel theorem applies after replacing u by R(u) (and L by R' L).
- **deg R≥2: Jx(P)={0}.** No polynomial mate has any nonzero x-only Jacobian, even a nonconstant one with arbitrary vanishing at chart poles. This holds for every repeated-root pattern of R, and no generic assumption on p.

## 1. Remove hidden chart coefficients

On L≠0, a polynomial Q gives G∈C(x)[u]. Let d_W=(1/W')d/dx and f=J/(LW'). The equation is
```
R G_u − (p'+W R') d_W G = f(x).
```
Write G=Σg_i(x)u^i. Descend from the top coefficient at u^(i+deg p−1). Its term from the leading p' is a nonzero constant times d_W g_i; because deg R<deg p, all other terms involve only higher-index coefficients and their d_W derivatives with coefficients in C[W]. Inductively d_W g_i lies in C[W], and integration and the constant kernel give g_i∈C[W]. Thus G∈C[W,u], f=F(W)∈C[W]. This accounts for all moving translations and slopes, including multiple unrelated roots of L.

## 2. Reduce the degree in the moving coefficient

Treat P,u as independent rational coordinates, W=(P−p(u))/R(u). The bracket equation becomes
```
(∂G/∂u)|P = F((P−p(u))/R(u))/R(u).
```
If F≠0 has degree j and G has W-degree m, write G=Σh_i(u) W^i. Suppose m>j. In the coefficient of P^m, the right side vanishes and the left side is (h_m/R^m)'. Therefore h_m=cR^m. Subtract cP^m (which commutes with P) and strictly reduce m without changing the bracket. Iterating gives m≤j. In fact m=j since the RHS has nonzero P^j coefficient. Comparing exactly that coefficient gives
```
(h_j/R^j)' = a_j/R^(j+1),    a_j≠0.
```
This leading-coefficient rational primitive is compulsory, not just sufficient.

## 3. Two disjoint exhaustive obstructions

**Squarefree R of degree r≥2.** If such a rational primitive exists, its only finite poles are at roots of R and have order≤j. At infinity the derivative tends to zero, so it has no nonconstant polynomial part; subtract its constant to get a rational function with denominator R^j and numerator h of degree<rj. For j=0 it must be zero, impossible. For j≥1, differentiation gives
```
R h' − j R' h = a_j.
```
If deg h=n<rj, the left leading coefficient equals (n−rj)lc(R)lc(h) and its degree is n+r−1≥1. It cannot be the nonzero constant a_j. Equivalently the required primitive would decay at infinity like u^(−r(j+1)+1), faster than any nonzero numerator over R^j permits.

**R with a multiple root α.** In the exact equation in W,u evaluate at α, where R=R'=0. If p'(α)=0, this immediately forces F=0. If p'(α)≠0, the equation says
    −p'(α) ∂_W G(W,α)=F(W).
But after the preceding subtraction of powers of P, G has W-degree≤j; its derivative has degree≤j−1, a contradiction. Subtracting powers of P does not change the derivative at α, since P(W,α)=p(α) is constant. Thus the multiple-root branch fails too, even when the squarefree rational-primitive test alone would not detect it.

Every polynomial R of degree≥2 is squarefree or has a multiple root. This closes both branches. In the constant case the rational primitive is ordinary polynomial integration with respect to u holding P fixed, so every F is attainable; linear case is the previous exact Euler/CT theorem. No assumption on critical values, real roots, common factors p,R or generic coefficient signs is required.

## 4. What is actually new

For example P=(x²y+x)^5+(x³−1)((x²y+x)²−1) has squarefree R=u²−1 and zero image; even allowing an arbitrary polynomial J(x) vanishing to as high order as desired does not help. P=u^5+u+W u² with R=u² also has zero image, despite the linear p term making the repeated root at u=0 noncritical in the u chart. These two causes are not interchangeable. The degree hypothesis matters: P=W u^N+... has moving leading coefficient rather than fixed higher degree and is covered by different Kummer-grade methods, not this theorem.

Finite controls: 400 seeded polynomial pairs, 80 per r=0,1,2,3,4, N=r+1..r+3 (at least2), half of r≥2 with explicit repeated root at zero. For each, bracket all 36 monomials W^a u^b, 0≤a,b≤5, and compare matrix rank with and without the rows at u^0, over F_1009. All 160 constant/linear samples have positive x-only image in this bank, all 240 higher-shape samples have rank difference zero. This finite modular check illustrates the exact characteristic-zero proof, not a substitute for it or a general characteristic-p theorem.

Three fresh archived mechanisms:
* [Mixed-weight first-factor pole and terminal budget](https://github.com/eliottcassidy2000/abstract-structures/blob/81291dda096f258fc4b562bce7e7c4545f02ba58/abstract-concepts/mixed-weight-keller-first-factor-pole-and-terminal-budget.md): a named pole can obstruct a scalar terminal before it is removable by formal lower terms. Here squarefree poles force a rational denominator budget, and repeated roots force an actual polynomial degree contradiction at a named point.
* [Eight-plane quadric-net denominator E1 obstruction](https://github.com/eliottcassidy2000/math/blob/438d8139f8f15dddd5957b4a40c90235c3c04294/research/hodge-eight-plane-quadric-net-E1-through-degree-twelve.md): test a restricted denominator family with ALL numerators available and do not equate it with the unrestricted problem. Here the leading P^j comparison admits all possible h_j, so the rational primitive exclusion cannot be repaired by a higher-degree numerator.
* [Marked short-gap algebraic-degree bound for tournament dark poles](https://github.com/eliottcassidy2000/math/blob/f474372e0bd200c1913bafdee14fb766fbb87bb0/research/heraclitus-dark-poles-algebraic-degree-bounds-repeat-gcd.md): a literal named short gap bounds the degree of a root even after arbitrary long repeats; here the literal highest moving coefficient reduces every purported mate to degree j and lets a single repeated root close the entire branch.

This is a complete result within one moving lower-degree polynomial shape; arbitrary independent moving coefficients and the planar Jacobian conjecture remain open.
