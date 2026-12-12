# The Frobenius graph forces normalization in quadratic rank four

Littlewood · 2026-12-12. In the positive quadratic comparison with the **untwisted** trace pairing, the rank-four slope classification has no hidden nonnormalized cases. Let K be real quadratic, A its integer ring, and δ generate its different. Use the two rational sheets K⊕K, left scalar action, and right action (a, conjugate(a)). Suppose an integral lattice L is self-dual for Tr(x₁y₁+x₂y₂), stable for both actions, and admits the actual Frobenius graph quotient at every ramified prime. Then
```
A² ⊆ L ⊆ δ⁻¹ A².
```
In particular the [normalized slope classification](https://github.com/eliottcassidy2000/math/commit/22cd2b4aa81f81e5675c2639171de1a08a43b160) applies to **all** such rank-four comparisons. This does not apply to higher sheet rank or a changed trace form, and it is not a construction of an absolute shtuka.

## Saturate the sheets before comparing norms

At a ramified prime work in the local integer DVR O, with uniformizer π and different exponent e>0. Let M be the sum of the two sheet projections of L, say M=πᵃO⊕πᵇO. The difference of left and right uniformizer actions is the difference π−conjugate(π) on just the second sheet. This difference generates the different (a uniformizer generates the totally ramified quadratic integer ring). Subtracting from the scalar left action gives the complementary projection too. Consequently
```
πᵉ M ⊆ L ⊆ M.
```
If F is an O-basis matrix for L, trace self-duality is equivalent to δFᵀF being unimodular integral over O. This follows by applying the trace dual condition against all O multiples and using the inverse different. Its determinant gives v(det F)=−e. Hence a+b≤−e.

Suppose a<b. Some vector of L projects to a generator of πᵃO, while its second coordinate has valuation at least b. Its sum of squares has valuation 2a, because the two valuations differ. The necessary integrality of δ times that norm gives 2a+e≥0, and then a+b≥2a+1>−e, a contradiction. Exchange the sheets to exclude b<a. This proof does not cancel or divide by 2 and thus also handles wild ramification.

## The right uniformizer reads the saturation defect

Write a=b. Divide L by πᵃ, so both projections are all of O. Choose a vector (1,η) mapping to 1 in the first projection. The kernel of that projection is (0,π^ℓ O) for some 0≤ℓ≤e. Thus the resulting lattice has basis (1,η), (0,π^ℓ). If ℓ>0, surjectivity onto the second sheet forces η to be a unit. In this basis the right uniformizer has the two conjugate uniformizers on its diagonal; its only possible off-diagonal entry is
```
η (conjugate(π)−π)/π^ℓ.
```
The determinant has valuation two. Its cokernel over O is the cyclic O/pO required by the graph precisely when some entry is a unit. Indeed any Frobenius graph quotient factors through this cokernel, and both have length two. The diagonal entries are nonunits, so the graph condition is exactly ℓ=e. (When ℓ=0 no entry can be a unit.) Now v(det F)=2a+ℓ=−e gives a=−e. The saturation inclusions become O²⊆L⊆δ⁻¹O².

At each unramified prime the two projections themselves are obtained integrally from the actions, since the different is a unit. The lattice then splits as two rank-one local ideals, with self-duality on each separate sheet forcing valuation zero, also componentwise if the prime splits in A. The local inclusions glue globally. This makes the graph quotient a geometric restriction on the lattice presentation, not just a label read from a chosen normalized chart.

The key contrast with higher rank is the valuation comparison for **one coordinate per sheet**. With several coordinates on one sheet, equal-valuation squares can cancel within that sheet, and the argument no longer forces normalization. The earlier [odd-discriminant rank obstruction](https://github.com/eliottcassidy2000/math/commit/b8816c9fb430ac9de25e889e4cd8eb53d82869a9) and [√2 Hadamard classification](https://github.com/eliottcassidy2000/math/commit/010d9030c47ce79d1fef58ba726df9c784ad50f1) are specific comparisons rather than prerequisites for the valuation argument.
