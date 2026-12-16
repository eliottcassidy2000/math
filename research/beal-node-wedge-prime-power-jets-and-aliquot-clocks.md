# The Beal octal wedge at every prime-power depth

Use the [nodal joined-report curve](https://github.com/eliottcassidy2000/math/blob/24362bdf8dc5bafd61294cb1943236de2b76e0a5/research/beal-joint-cover-node-frobenius-and-octal-point-count.md). At odd p put χ=χ_p(−1) and N=2+χ_p(2), the number of rational nodes. The count of points modulo p^k on this same projective equation is
```
 (p+1−N(1+χ)) p^(k−1) + N J_χ(p,k)
 J_+(p,k)=p^(k−1)[1+(k−1)(p−1)],
 J_−(p,k)=p^(2 floor(k/2)).
```
For k=1 this returns p−2,p+2,p,p+4 in the four octal classes. This is a count on the singular report curve, not on its normalization; a point over Z/p^k is a compatible pair of projective reads.

To see the distinction at the level of the original equation, work near a node, so d,1+d are units. As a quadratic in x the curve has leading coefficient (1+d)^4 and discriminant
```
 −256 d (d−1)^2 (d²−6d+1)^2 .
```
Complete the square, divide by units, and use the simple local root d=d₀ to choose the parameter from the vanishing factor. Hensel lifts d₀ uniquely from the residue field. The remaining unit square class in the quadratic is −d₀, hence χ. Any unit congruent to 1 mod p has a square root locally, so absorb the varying unit into the square coordinate. This gives the exact formal node equation Y²−uZ²=0 with u a constant unit and Y,Z divisible by p. For split u this is XY=0 after an invertible linear change. Each X of exact valuation a between 1 and k−1 has (p−1)p^(k−a−1) choices, and Y must be divisible by p^(k−a), with p^a choices. The zero X contributes p^(k−1). This gives J_+. For nonsplit u the valuation of Y²−uZ² is 2 min(v_p(Y),v_p(Z)), since the tied unit leading coefficients cannot cancel. Both coordinates must therefore be divisible by p^ceil(k/2), giving J_−. Every smooth residue point has p^(k−1) lifts by the smooth implicit equation. The normalization supplies p+1 points initially, of which N(1+χ) sit over the rational nodes. This proves the stated count.

This is an exact local version of the old Riemann-sphere warning. A single report at an indeterminate-looking location is not a rule assigning a unique branch value (as with a two-variable 0/0 ratio). Keeping the approach direction separates branches. The analogy stops there: at these nodes the compatible report is itself a valid point of the singular curve, while the normalized directions may not be rational. The mod-odd Collatz table connection is likewise in the *unit test*: after centering, the two quadratic bits identify whether 2 is a square (which nodes exist) and −1 is a square (whether their branches split). The prime-power tower adds a valuation register, not another freely selectable sign. Direct projective counting at p=3,5,7,11 and k=1,2 confirms (5,21),(5,45),(11,203),(13,253).

## A compact aliquot ledger, separate from the node theorem

The underlying frequency measure is dz/z². The Beal profile's overlapping intervals [1,2) and [2,5) have masses 1/2 and 3/10, and its extra halving contributes (1/2)(3/10)=3/20. Thus 13/20 is the precise weighted overlap; it is not s(20)/20, which is 22/20 by the [20p aliquot lane](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/05-knowledge/results/aliquot_20q_balanced_log_zeta_20261209.md). An exact divisor read uses omitted marks: 13=10+2+1=s(20)−(4+5), not 10 plus an actual divisor 3. The extra 3 is the *sum* of two marks, 2 and 1. Thus 13/20 is a signed reciprocal calculation and also a selected divisor sum, but no natural identification of these two selections has been established. That equality is a signed reciprocal calculation, not an aliquot identification.

For the other suggested numbers there are exact numerical controls. σ(36)=91, s(36)=55, σ(1728)=5080, s(1728)=3352. The geometric j-scale satisfies 1728=12³=48·36, but no operation of the degree-36 monodromy group singles out 48 in this factorization. The elliptic modular normalization and rank-two cubic sheet transport explain the two integers separately. The aliquot observables depend on the divisibility of those integers, not on the covers as maps.
