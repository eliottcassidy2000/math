# The sole pure oriented shear is the half-clock, at every dyadic depth

Let n=2r≥8 be a power of two. For any maximal repaired pure-orientation chart at that depth, the only nonidentity pure switching symmetry whose linear part fixes both W=t^rV pointwise and V/W pointwise is **J^r=1+t^r** (after removing a translation). This half-clock is intrinsic to the oriented switching class: the [support graph recovers W](https://github.com/eliottcassidy2000/math/blob/3ade4ecb0eebd51f05d6a7e0774b52794a75c93a/research/frobenius-dyadic-support-graph-affine-rigidity.md), and the oriented chart distinguishes J^r among all shears. This does not yet identify the entire cyclic clock.

## Reduce to a single impossible commutator

Linear pure chart symmetries in the support shear kernel form an elementary abelian group, since all shears S_L:(x,w)↦(x,w+Lx) add. The group is a linear space of symmetric L and is stable under conjugation by J. Its invariant elements are exactly 0 and L₀, where L₀ is the shear for J^r: a commuting pure linear symmetry is a power of J by the [free residual centralizer theorem](https://github.com/eliottcassidy2000/math/blob/fa95a63858f458f9d5b41083d777cd57c47978ca/research/frobenius-all-dyadic-clock-chart-unmarked-exact-count.md), and the only such powers inducing the identity on the quotient are 1 and J^r. If the shear space were larger, the nilpotent map (conjugation by J)−1 would have a vector mapped to the sole nonzero invariant L₀: take the last two nonzero locations in a Jordan chain of length at least two.

Put R=F₂[t]/t^r for the quotient, p=t^(r−1) in R, and identify W=R* using the polar pairing on the full block. The map L₀:R→R* is invertible; write A=L₀^(-1)L. The hypothetical shear then gives
```
J_R A J_R^(-1) + A = I.
```
Thus [A,J_R]=J_R. Also A is self-adjoint for the pairing L₀ because L is symmetric. The clock-character equations in [the low-rank shear obstruction](https://github.com/eliottcassidy2000/math/blob/c6e694289efe05a14e0055d0e473c9b98c1cd07c/research/frobenius-oriented-charts-exclude-low-rank-nonalternating-shears.md) give the further condition A²p=Ap: the character forced by commutation with J^r is represented by Ap, and squaring the candidate shear imposes L(Ap+p)=0. This condition applies at every rank.

## The first coefficient is forced to be both zero and one

With J_R multiplication by 1+t, a particular solution to [A,J_R]=J_R is the derivation A₀=(1+t)d/dt. It is defined on R because r is even. Any other solution differs by multiplication by d(t), since the difference commutes with the cyclic Jordan block. Write A=A₀+d. Since A₀²=A₀,
```
A²+A = multiplication by (1+t)d'(t) + d(t)² + d(t).
```
Evaluating on p reads the constant coefficient, which is d₁ (the constant d₀ satisfies d₀²+d₀=0). Hence the involution condition A²p=Ap forces d₁=0.

But choose the canonical high form with parameter 1+u, u=t²/(1+t), using a clock-preserving unit as in the [norm chart](https://github.com/eliottcassidy2000/math/blob/bc659469c539b918f42053980e9abf65fa24fb8b/research/frobenius-all-rank-square-form-centralizer-orbits.md). Then
```
L₀(x,y) = [t^(r−1)] F·x*·y,    F=(1+t)^(r−1)(1+u).
```
Indeed multiplication by t^r is the original invertible shear from the quotient to W, and its star is t^r in the full ring. The derivation A₀ commutes with star. Formal integration by parts in Res F·x*·y dt/t^r (the derivative of t^(-r) is zero) shows that its adjoint differs from A₀ by multiplication by
```
(1+t)F'/F + 1 = u/(1+u).
```
Consequently self-adjointness of A says d+d*=u/(1+u). The t² coefficient of d+d* is exactly d₁, while on the right it is 1. This contradicts d₁=0.

Thus no generalized Jordan vector is available in the shear space, and the half-clock is its only nontrivial element. The missing direction reconstruction and this half-clock are **intrinsic** under any switching-class isomorphism (also if followed by global converse, which conjugates pure symmetry groups to pure symmetry groups). The two-coefficient obstruction resembles a paired Ferrers carry, but here a derivative and the trace-adjoint condition impose genuinely opposite bits. This is the common marked comparison, not two independently adjustable local signs. It leaves open whether identifying the half-clock suffices to identify the full cyclic clock at all depths.
