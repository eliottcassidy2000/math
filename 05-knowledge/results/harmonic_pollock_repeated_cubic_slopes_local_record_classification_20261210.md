# Repeated slopes classify the first local record of four equal-leading cubics

December 10, 2026. The identical-perturbation progression in the seminar has record exponents 4,0,1,0,2 as the number of modified slots changes. The [simple-pole calculation](https://github.com/eliottcassidy2000/math/commit/330d84e405904c30df1d1f0b22d41e5d2d96d3f4) extends beyond identical perturbations: whenever at least two rational slopes repeat, the full good-prime first-order coefficient depends on their multiplicity pattern. In particular a repeated slope plus two distinct remaining slopes gives no bonus, even if all three slopes are nonzero.

Let a≠0 and b_i be fixed rationals, and count
    Σ_(i=1)^4 (a x_i³+b_i x_i)=N.
At all primes outside a finite coefficient-dependent bank, uniformly in integral N, the following table holds (χ is the quadratic character):
    
    slopes                         coefficient of 1[p|N]/p    error
    all equal, nonzero                       2                 O(p^(-3/2))
    two distinct pairs, both nonzero         1                 O(p^(-3/2))
    two distinct pairs, one zero         1+χ(−3)              O(p^(-3/2))
    a repeated pair, other slopes unequal   0                 O(p^(-3/2))
    
The all-zero case is the separately recursive [four-cube case](https://github.com/eliottcassidy2000/math/commit/999cf9e0d72d09f9a02b56ca397fcac979def5f5). The present argument does not classify four distinct slopes. In the displayed order, the corresponding large-prime maximal record orders are square-log, one-log, one-log, and bounded. In the third row the 2/p bonus is confined to split primes of Q(√−3).

## The new case: keep one same-slope pair and one unequal pair

Write the slopes b,b,c,d with c≠d. Reverse signs on the last pair using oddness. In sum/difference coordinates (s,u) and (t,v), put A=a/4, B=(c−d)/2, H₁(s)=A s³+b s, H₂(t)=A t³+(c+d)t/2. The equation becomes
    H₁(s)+3A s u² − H₂(t)−3A t v²−Bv = N.
Exclude p=2,3 and primes dividing a, nonzero slopes, c−d, c²+cd+d², or the coefficient denominators. No N-dependent exclusion is needed in this case.

For t=0 the variable v is linear with nonzero coefficient, so that entire axis, including the origin, contributes exactly p². For s=0 and t≠0, the variable u is free and the quadratic discriminant in v is
    Δ_N(t)=B²−12A t(H₂(t)+N).
It has degree four, no cubic term, and nonzero leading and constant coefficients. Over an algebraic closure it is a square up to scalar only if N=0 and the square of the quadratic coefficient equals four times the leading times the constant coefficient: the cubic coefficient forces the square root's linear term to be zero. Substitution gives precisely c²+cd+d²=0, excluded. Thus the axis contributes p(p−1)+O(p^(3/2)) by the quadratic character bound. The quartic has a simple root as well: if all roots were multiple, a degree-four polynomial with no simple roots would be a square (root partitions 2+2 or 4).

For s,t≠0 complete the square in v. The product of the two quadratic coefficients has squareclass st. The exceptional plane curve is
    H₁(s)=H₂(t)−B²/(12A t)+N.
It is geometrically irreducible: as a cubic in s over an algebraically closed rational function field in t, reducibility would give a rational root s(t); the simple pole at t=0 cannot be a pole of H₁(s(t)), whose pole orders are multiples of three. On the normalization st is nonsquare, as a simple nonzero root of Δ_N gives a point on s=0 where s is a uniformizer. The resulting quadratic-cover character sum is O(√p), uniformly in N: the curve and the cover have bounded degree, and deletion of the axes or normalization contributes only O(1) corrections to the relevant counts. The bare −χ(st) contribution of the quadratic fiber sums to zero over nonzero s,t. Consequently this box contributes p(p−1)²+O(p^(3/2)). Adding the three pieces gives p³+O(p^(3/2)), with no 1/p term.

The same order governs all higher conductors. A nonzero slope gives simple stationary phase, O(p^(j/2)) for primitive sums mod p^j. A pure cube gives O(p^(2j/3)), and exactly p at j=2 (only the zero stationary residue survives). With at least one nonzero slope the worst case is three pure cubes: the normalized p² coefficient is O(p^−2), and for j≥3 it is O(p^(−j/2)). Thus the entire higher tail is O(p^(−3/2)).

## Two like pairs and the record interpretation

For two pairs with slopes b and c the paired exceptional condition is H_b(s)−H_c(t)=N, with H_b(s)=A s³+b s. If b≠c, a line component would force s=κt, κ³=1, bκ=c and N=0, by comparing coefficients. Exclude also the finite bank dividing b³−c³. The irreducible curve has nonsquare st: when the second slope is nonzero, set s=0 and choose a simple nonzero root of H_c(t)=-N; when only the first slope is nonzero swap pairs. Thus the twisted curve contribution is only O(p^(3/2)) in the four-variable count. At N=0 the two collapsed sums produce the one origin bonus. A zero slope in one pair additionally gives an axis on which the discriminant is −3 times a square (use d²=−s²/3 on that pure pair), contributing χ(−3)·p². The other axes, or the same axes off N=0, have nonsquare character polynomials and only square-root errors. With equal nonzero slopes the diagonal of the paired cubic supplies the familiar second +p² term, as in the [homogeneous local bias](https://app.slack.com/archives/C0CR5PHT4LR/p1796901383857029). The same higher-prime-power bound as above applies in every nonpure row.

A bonus of 2/p at all large primes gives a squared-log record by Mertens and a primorial comparison. A bonus of 1/p gives a one-log record, as does 2/p only at the split primes of density one-half in the third row (prime products in the two fixed mod-3 classes). With no bonus, the good-prime product of the uniform summable errors remains bounded above and away from zero. These statements concern the arithmetic coefficients, not the pointwise size or positivity of a four-summand representation count.
