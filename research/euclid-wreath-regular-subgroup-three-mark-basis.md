# Exactly three individual regular subgroup marks expose the full visible action

[Hadamard's regular-mark action](hadamard-wreath-regular-mark-bank-kernel.md) has an inevitable C_p² kernel on all regular subgroups of the odd-prime tournament wreath group W. The minimal number of **individual** regular subgroups needed to attain exactly that same kernel is three, uniformly in p. There is also a closed count of such triples. This is not the two conjugacy-class repair for Inn W: the pointwise stabilizer of individual subgroups need not contain all inner automorphisms.

## Normal form

Write A=F_p[T]/T^(p−1), I=TA. In Hadamard's affine formula the lifted multiplier is a unit. For each fixed r∈F_p× it can be absorbed independently into the choices of unit and translation, giving exactly the visible actions
```
v ↦ U σ_r(v)+B,     U∈A×, B∈I.
```
Use X=log(1+T) in this truncated algebra (denominators through p−2 invertible), so σ_r(X)=rX. The carry is the constant coefficient.

## Two marks never suffice; three exactly when an exponent gcd is one

If all chosen marks have the same carry, choose one of them v₀ and take r=1, U=1+X^(p−2), B=(1−U)v₀. This is a nonidentity visible map fixing every chosen mark, since the differences from v₀ lie in I and X^(p−2)I=0.

Otherwise order two marks v₀,v₁ with distinct carries. Their difference d=v₁−v₀ is a unit. Fixing both forces U=d/σ_r(d) and B=v₀−Uσ_r(v₀). This B lies in I and the map exists for every r, giving exactly p−1 possibilities. In normalized coordinates h=(v−v₀)/d the surviving action is simply h↦σ_r(h). For a third mark write h=h₀+∑h_i X^i. The remaining stabilizer in the visible action has order gcd(p−1,{i≥1:h_i≠0}), with empty-index gcd p−1. Thus 0,1,X is an explicit basis of three marks; it works even though its third mark has zero carry. More generally for any bank with a distinct-carry pair, take the gcd of all active exponents over its remaining normalized addresses.

## Number of good ordered triples

Put S=∑_(e|p−1) μ(e) p^floor((p−2)/e). This counts coefficient vectors (h₁,…,h_(p−2)) with exponent gcd one by Möbius inversion, since allowed exponents for a subgroup of order e are precisely multiples of e. The constant h₀ can be selected independently. Choose v₀ in p^(p−1) ways and v₁ of different carry in (p−1)p^(p−2) ways. Triples with three distinct carries contribute (p−2)S third marks per such ordered pair. Triples with exactly two carries contribute 2S when the first pair have different carries. This latter count sees exactly two of the three possible placements of the single exceptional carry in an ordered triple, so its full contribution is 3S per ordered pair. All-same-carry triples contribute zero. Therefore the total count is (p²−1)p^(2p−3)S, and the proportion among uniformly random ordered triples (with replacement) is (1−p^(−2))S/p^(p−2). At p=3 this gives 432 good ordered triples of 729. The subgroup-only bank still cannot see the central shear in its unavoidable kernel; a basis here means a basis for the visible quotient action.
