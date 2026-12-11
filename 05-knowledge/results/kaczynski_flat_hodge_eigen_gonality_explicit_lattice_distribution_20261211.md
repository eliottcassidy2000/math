# The flat-Hodge square-lattice distribution, for gonality and gonal pencils

For prime p, choose the slope b/a uniformly in F_p^× in the flat tetrahedral family with branch weights ±a,±b. Let L be [Euler's eigenfunction degree](https://app.slack.com/archives/C0CR5PHT4LR/p1796997887320079). Then L/sqrt(p) has the following explicit limiting distribution:
```
 F(t) = t²/ζ(2)                                       for 0≤t≤1,
 F(t) = [t²−I(t²/2)]/ζ(2)                             for 1<t<sqrt(2),
 I(λ) = ∫_(1−λ)^λ log(λ/x) log(λ/(1−x)) dx.
```
It is zero for t≤0 and one for t≥sqrt(2). In particular the median is π/sqrt(12), and the Pythagorean extreme is a logarithmically corrected quadratic tail: if v=1−t²/2 tends to zero from above, then
```
  1−F(t) = v²/ζ(2) [log(1/v)+3/2] + O(v³ log(1/v)).
```
By [Shannon's stronger Newton-parallelogram theorem](https://github.com/eliottcassidy2000/math/blob/dc31899c5609b35d95d2b2797041dad5e691fe93/05-knowledge/results/shannon_flat_hodge_exact_gonality_newton_parallelogram_20261211.md), using [Castryck–Cools](https://arxiv.org/abs/1402.4651), this is now the law of **actual gonality over the full range**, uniformly in the four distinct branch positions. All gonal pencils come from shortest lattice directions. Hadamard's deck guard also proves the lower window independently.

## Exact finite lower range

For an integer T with T²<p, the number of slopes attaining L≤T is exactly twice the number of relatively prime positive integer pairs (x,y) with x+y≤T. A short vector has both coordinates nonzero, and if its ordinary integer gcd is >1 it can be divided by that gcd because the latter is a unit mod p. For each positive primitive pair use the two slopes ±y/x. If two represented directions coincide modulo p, their determinant is a multiple of p and has magnitude at most T²<p, so the primitive directions coincide over Z. This yields, in particular, the elementary t²/ζ(2) law for t<1 by ordinary coprime lattice counting.

If true gonality d is at most T≤floor(sqrt(p)), then for all sufficiently large prime p the genus p−1 and this d satisfy both inequalities of Hadamard's guard. Its preserved pencil gives a deck eigenfunction (a trivial deck action would require degree at least p). Thus d=L whenever d lies in that lower window. Conversely L≤T gives d≤T from the explicit eigenfunction. The two CDFs are therefore identical there, not just close in distribution.

## The upper range is a two-ray overlap integral

Normalize each index-p congruence lattice by p^(-1/2). The uniform family of its p+1 projective slopes equidistributes in the space of unimodular lattices by [Clozel–Oh–Ullmo's Hecke equidistribution theorem](https://ullmo.ihes.fr/publications/COU-Invent.pdf). Removing the two axis directions does not change the limit. Rotate by 45 degrees using the determinant-one map (x,y)↦(x+y,y−x)/sqrt(2). Then the ℓ¹ condition becomes a square condition of radius u=t/sqrt(2). Square boundaries have Haar measure zero.

Let R count primitive unoriented lattice rays in that square. Its mean is 2u²/ζ(2), by the primitive Siegel mean (or by unfolding the first column). For u<1, there can be at most two. Indeed, a pair of independent vectors there has integer determinant strictly below 2 in magnitude, so it is a basis. If a third ray exists, the determinant bounds with both basis vectors force its basis coordinates to be (±1,±1). Choose signs so it is v+w. Then for each coordinate the pair of coordinate values of v,w lies in the hexagon |x|,|y|,|x+y|≤u. The maximum determinant of two points of that hexagon is u² (check its six vertices), contradicting the basis determinant 1. Thus the desired probability is exactly E R−E binom(R,2) in the Haar model.

Unfold the second term over positively oriented lattice bases. Each unordered pair of unoriented basis rays gives four positive bases by signs and order. In the Haar coordinates dV=δ(det−1)dM on determinant-one matrices, the lattice quotient has covolume ζ(2): writing the first column as v and the second as v^perp/|v|²+sv gives dV=dv ds, and the primitive stabilizer has s-period one. Thus the pair mean is one fourth of the square-restricted oriented basis volume divided by ζ(2).

For u²≤1/2 that volume is zero. For 1/2<u²<1 both terms in the determinant must have the sign contributing positively, since neither product alone can reach 1. There are four allowed sign patterns, and the positive product of two uniform coordinate measures on [0,u] has density log(u²/x) on 0<x<u². Therefore the square-restricted basis volume is 4I(u²), proving the displayed law. It reaches one at u=1, since I(1)=2−ζ(2). Differentiating the integral gives dF/dλ = 2(1−λ)/(λζ(2))·[1+log(λ/(1−λ))], from which the upper tail follows. No spectral assumption gives the result: the only equidistribution input is the Hecke theorem.

As a numerical check, over all 100,002 nonzero slopes modulo 100,003, the fractions at t=1,1.1,1.2,1.3 are 0.60805, 0.73249, 0.85288, 0.94824; the proposed limits are 0.60793, 0.73249, 0.85133, 0.94723.

## An exact finite divisor formula for tied minimum pencils

For odd prime p, there are never more than two shortest rays, because their length T satisfies T≤sqrt(2p) and equality is impossible. A tie cannot lie at or below sqrt(p). There is an exact census of all tied slopes:
```
  2 Σ_(odd T; sqrt(p)<T<sqrt(2p))
       #{ U,V≥1 : U V=2p−T² and max(U,V)≤T−2 }.
```
Here U,V are ordered, and the count is on all p−1 nonzero slopes, not modulo sign or inversion. In particular only O_ε(p^(1/2+ε)) slopes have two gonal pencils, so a random flat cover at prime degree has a unique minimum pencil with probability tending to one.

Proof: choose each vector representative with positive x-coordinate. If two vectors of length T have y of the same sign, their nonzero determinant is T(a−b) up to sign, impossible for magnitude p because T<p. If their y-signs differ, write the two representatives as (a,T−a) and (b,−(T−b)), with 1≤a,b≤T−1. Their determinant has magnitude p, so
```
                  (T−2a)(T−2b)=T²−2p.
```
In particular T is odd and the two factors have opposite signs. Take their absolute values U,V, and choose which sign is positive. Conversely each such choice gives a pair of integer vectors with determinant p and positive first coordinates. They generate an index-p congruence lattice with a nonzero slope. The two independent vectors of length T are automatically shortest: any shorter primitive ray would be a third ray in the same diamond, which the two-ray lemma forbids. The two-vector description is unique for that slope since the two y-signs differ. The stated bound now follows by the divisor bound summed over O(sqrt(p)) integer values of T.
