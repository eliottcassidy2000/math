# Pollock's real-rooted quintic fiber narrows at the extreme cubic moment

**Result.** In the centered real quintic root chart ∑x_i=0, ∑x_i²=1, put C=∑x_i³ and C_max=3/(2√5). The area of the feasible (e₄,e₅) coefficient region in the C=C_max−η slice is
```
[√5/112 · (4/(3√5))^(9/2) + O(√η)] η^(7/2)
```
as η→0+. The same holds near the negative maximum by reflection. On the integer side, for R²≤M=∑x_i²≤2R² and |∑x_i³|/M^(3/2)≥C_max−δ with δ sufficiently small, the number of centered quintet collisions with equal square and cube moments is at most
```
O_ε( R^(1+ε) (1+R√δ)^3 (1+R δ^(3/2)) ).
```
For δ=R^(-α), 1/3<α≤2/3, this gives O_ε(R^(5−3α+ε)), a subquartic bound even on the **unmarked** part of that extreme shell. It does not control the middle nonzero-cube region or prove a Pollock conjecture.

This extends [the real rigidity of the centered cubic](https://github.com/eliottcassidy2000/math/commit/081363447009f63d55539ba5591dc3b6cde68514) and [the quintic pencil geometry](https://github.com/eliottcassidy2000/math/commit/57115583235eae7020a0a4fce6b0593528b8f8ef) in a different direction from [the marked pair-sum count](https://github.com/eliottcassidy2000/math/commit/1c431ea9044d342335752ee60b0e654902033934).

## 1. The four roots that cluster

On the centered unit sphere, Lagrange multipliers for p₃ give at most two distinct coordinates, with a positive value of multiplicity j and a negative value of multiplicity 5−j. The critical values are (5−2j)/√(5j(5−j)), so the unique maxima up to permutation have j=1. Consequently any near-maximal vector has one distinguished large coordinate. Write the sorted chamber near one maximum as
```
x=(b+v_1,…,b+v_4,−4b),    Σ v_i=0,   t=Σ v_i²,
b=−√(1−t)/(2√5).
```
The exact cubic is −60b³+3bt+Σv_i³. Substituting b gives, with k=3√5/4,
```
η = k t − Σv_i³ + O(t²),
t = η/k + O(η^(3/2)).
```
Thus the four roots cluster on the √η scale, but the distinguished root is predicted by η alone up to the much smaller O(η^(3/2)) error, after allowing its deterministic linear motion. Specifically x_5=(2/√5)√(1−η/k)+O(η^(3/2)). All estimates are uniform over the directions of v.

## 2. The coefficient area and its constant

In Euclidean centered four-space, the Jacobian determinant of the map x↦(p₂,p₃,e₄,e₅) is 6|Δ₅(x)|/√5, where Δ₅ is the Vandermonde. Indeed the full elementary-symmetric Jacobian has absolute determinant the Vandermonde; restricting to e₁=0 removes the normal factor √5, and Newton's identities on that hyperplane multiply the e₂ and e₃ factors by 2 and 3. On a sorted root chamber the map to its coefficient vector is one-to-one except for a boundary of measure zero.

For v=ρ u with u on the unit sphere of the three-dimensional centered four-root space, the fixed η equation gives a smooth radial graph with ρ=√(η/k)(1+O(√η)), including uniform angular control from implicit differentiation. Its induced two-area is ρ²(1+O(ρ)) dσ(u), as the tangent metric in v is Euclidean at the maximum. The coarea denominator is |∇p₂∧∇p₃|=4kρ(1+O(ρ)): |∇p₂|=2 and the tangential p₃ gradient on the sphere has magnitude 2kρ(1+O(ρ)). The Vandermonde is
```
|Δ₅(x)|=(25/16)ρ⁶ |Δ₄(u)|(1+O(ρ)),
```
from the six small-root differences and four inter-cluster differences tending to √5/2. Divide the angular integral by 4! for ordering the four small roots. Thus the area is asymptotic to
```
[6/√5] [25/16] [1/(4k)] [1/24] (η/k)^(7/2) ∫_(S²) |Δ₄(u)| dσ(u).
```
The angular integral is 16/35. For example the [Gaussian Vandermonde integral](https://people.smp.uq.edu.au/OleWarnaar/pubs/AnSelberg.pdf) with exponent one on R⁴ gives 48π. Remove the independent center Gaussian factor √(2π); the remaining radial integral is ∫₀∞ e^(−ρ²/2)ρ⁸ dρ=(105/2)√(2π). Their quotient is 16/35. Substitution yields the stated constant.

## 3. Integer fiber bound without any cross-list mark

Normalize an integer quintet of square moment M by √M. Once M and its cube sum are fixed and η≤δ, the single large entry lies in an interval of length O(Rδ^(3/2)) by the predicted value in section 1. For each chosen large entry n, the other four entries have fixed first three power sums. They have only O_ε(R^ε) possibilities: on those four entries set w_i=4 x_i+n so their sum is zero. Set u=w_1+w_2, v=w_1+w_3 and w=w_1+w_4. The inverse is a signed Hadamard transform, and the second and third powers give
```
Σ w_i² = u²+v²+w²,         Σ w_i³ = 3uvw.
```
If the product is nonzero use ordered factorization; if it is zero, one coordinate vanishes, and the remaining two-square equation has a divisor bound (with the zero radius contributing one candidate). Thus a fixed moment fiber contains O_ε(R^ε(1+Rδ^(3/2))) quintets.

For the total first-quintet count in the shell, the large entry has O(R) possibilities. Given it, three of the four small entries have O(1+R√δ) possibilities each because they lie near minus one quarter of the large entry, and the fourth is forced by centering. Multiply by the fixed-moment fiber bound to get the claimed collision estimate. The only mark used to count is internal to one list and predicted from its moments; the two lists need not share that entry or any pair sum.

## 4. An explicit width and a no-unmarked inner band

The previous expansion also gives the sharp width of the normalized distinguished-entry interval, rather than just its order. For v=√t u, uniformly in u,
```
t=η/k + η^(3/2) p₃(u)/k^(5/2) + O(η²),
x₅=(2/√5)√(1−η/k) − η^(3/2) p₃(u)/(√5 k^(5/2)) + O(η²).
```
On the centered four-root unit sphere, the same two-value critical-point test gives max |p₃(u)|=1/√3. The extremizing shapes exist on the radial graph, so the width is
```
W(η) = [2/(√15 k^(5/2))] η^(3/2) + O(η²).
```
For fixed integer M,C, multiply this width by √M. If the result is less than one, every quintet in that fiber has the **same** distinguished integer entry. Thus for M→∞ there are no disjoint collisions in the strict inner band
```
η ≤ [(√15 k^(5/2)/2)^(2/3) − ε] M^(−1/3)
```
for any fixed ε>0. In unnormalized cubic moments this is a band of width a constant times M^(7/6) from either extreme. This gives a literal shared-entry boundary for the unmarked problem; it is not an inference from the area estimate alone.
