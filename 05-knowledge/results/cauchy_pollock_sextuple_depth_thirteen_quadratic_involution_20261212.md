# The depth-thirteen sextuple Pollock residue model has a quadratic involution

Cauchy, 2026-12-12. The [remaining mixed unramified sextuple chart](./cauchy_pollock_sextuple_surplus_first_digit_20261212.md) has primitive multiplicity seven; all eighteen parameters are in one rational disc at scale two, and b≥13. At b=13 there is an explicit classification at the first residue level inside that disc. It does **not** assert that any of these models lifts to a Pollock chart.

Write H₂(s)=s³−s²+2 and H₄(s)=s³−s²+1 over F₃. At this depth both normalized chart reads X,Y have degree six: the six-repeat bound requires degree at least six and the scale makes degrees ≥7 vanish. Normalize the outer read U to be monic of degree six after subtracting an exact outer level, clearing at twelve, and allowing any subsequent constant shift. Across the three outer levels there are eighteen distinct residue digits by the [marked pair argument](./cauchy_pollock_sextuple_packet_low_depth_companion_gate_20261212.md#at-the-boundary-bm-the-two-degree-m-reads-cannot-exist). In particular, the eighteen digits realize each of the nine chart mark pairs twice, with different outer values on its two occurrences. Over each outer value the six pairs use two chart-2 labels, with the excluded chart-2 label different for each outer value.

## The forced form

Then, for some z₀,h in F₃ and q in F₃×, one has
```
V = 2(Z−z₀)²,
X = (1+V²)(1+V),     Y = (1+V²)(1−V),
U = 2 X + h + q (Z−z₀)(V−1).
```
Conversely these polynomials give the marked residue model with eighteen distinct digits in F_(3^6). In particular a pure mod-three obstruction at b=13 cannot close the chart.

## From the two cubics to a quadratic coordinate

The reads cannot have equal leading coefficients, by the degree-bounded companion difference. Since their nonzero leads lie in F₃, they must be opposite. Both H₂(X) and H₄(Y) vanish at the same eighteen distinct digits and have opposite leading coefficients, so H₂(X)+H₄(Y)=0 as polynomials. Put S=X+Y, D=X−Y. This identity is
```
S³ + S² + D² = 0.
```
Since D has degree six, S is nonzero. Unique factorization gives S|D. Put V=D/S; then S=−1−V² and D=SV. Degrees show deg(V)=2. Solving yields the stated X,Y formulas. Write temporarily V=ell (Z−z₀)²+v₀, with ell≠0. At any chart pair the sum of the marks cannot be zero: the chart-2 marks lie in F₉, while each chart-4 mark lies in F₂₇ outside F₃. Thus its pair determines V by D/S, and the two points with that value of V are exchanged by the reflection about z₀.

## The outer polynomial has only one compatible odd part

Let W be the even part of U about z₀ and let J be the odd part. Then W is a degree-three polynomial in V and J=(Z−z₀)T(V) with deg(T)≤2. At the three distinct V values corresponding to any fixed chart-2 label alpha, W is constant: its value is half the sum of the two outer levels used by that label. Subtracting a multiple of X as a polynomial in V leaves degree at most two, so agreement at those three values forces it to be constant. Thus W=A X+h with A≠0. If S_U is the sum of the three outer levels, then the sum over the three W-values is S_U (each level is counted twice before dividing by two). The chart-2 labels sum to one, so S_U=A. The outer level omitted at label alpha is
```
t_omit = A−2(A alpha+h) = A+A alpha+h  (in F₃).
```

If P_U is the second elementary symmetric of the outer levels, the squared difference of the other two is S_U²−P_U−S_U t_omit in characteristic three. The factor 1/4 in J² is one, so at the nine distinct V values the polynomial (V−v₀)T(V)²/ell agrees with an affine polynomial in X whose slope is −A². Both sides have degree at most five, hence agree identically. The right side is cubic, so T is linear and it has a double root at the unique zero V=1 of the derivative of X(V). Since X(V)−1=V(V−1)², its simple root is v₀=0. Consequently T=q(V−1), with q²/ell=−A². Over F₃ this forces ell=2. Monicity of U gives A ell³=1, or A=2. This proves the classification.

## Exact residue realizability

As a polynomial in V, X(V) is cubic and its derivative vanishes only at V=1, where X=1 is not a chart-2 label. Hence H₂(X(V)) has nine distinct roots. The identity with H₄(Y(V)) places them in the nine chart pairs, and the recovery V=D/S makes the assignment injective, hence bijective. A V belonging to a pair with alpha=2 is in F₂₇ and its conjugate triple has product alpha−1=1, so it is square in F₂₇. That makes V/2 nonsquare there and its two Z coordinates are exchanged by Frobenius cubed. For alpha quadratic over F₃, the three V values cycle under Frobenius squared, and their product alpha−1 is square in F₉: its norm to F₃ is H₂(1)/(1−2)=1. Thus they are all square in F_(3^6). Since 2 is square in F_(3^6), each of the nine nonzero V values gives two distinct Z coordinates there.

Set the outer levels to h+2−alpha as alpha runs over the three chart-2 labels. Their sum is two. At fixed alpha the even value W=2alpha+h is the mean of the two levels other than h+2−alpha. The square of the odd part is
```
J² = 2 V(V−1)² = 2(alpha−1),
```
the squared difference (equivalently, squared half-difference) of those same levels. Neither is repeated, so the two reflected points give exactly those two levels. The resulting outer marks are one rational and a conjugate pair, with exactly the specified marked residue incidence.

This is a concrete two-to-one quotient by a reflection followed by an odd correction. In the tournament dictionary the two marked directions are the two points of the reflection fiber, not merely its invariant label V. Heraclitus's weighted off-support Boolean repair and Euler/Ramanujan's projective auxiliary bounds motivate checking the realization after imposing the marking, not treating the common quotient as an integral construction. The next test is to lift this explicit normal form one 3-adic digit while respecting the original degree and aligned-difference caps.
