# One face-local scalar locates a failed Witt face

In the named degree-60 quartet, all faces are individually liftable but not all on one packet. The [projected first-digit equations](https://github.com/eliottcassidy2000/math/blob/6911f4ac289c2659b777d9202295b286699f0ed9/research/project11-degree60-four-face-obstruction-all-digits-full-ambient.md) give a stronger diagnostic: **one scalar read of one face is necessary and sufficient to name a failed face of the pair 012,013**, for any common lifted packet reducing to the reference one. The test is transported uniformly to all [sixty mixed lines](https://github.com/eliottcassidy2000/math/blob/a8ed18231e41a02b5d3b86228a6512b51e009718/research/project11_degree60_mixed_line_orbits_exact_four_lift_cover.md). The statements concern mod 25 and therefore also detect failure at every greater precision.

Use the [full-ambient normalized trace projection](https://github.com/eliottcassidy2000/absolute-shtuka/blob/80cebbd490f732cb9bcacb404a2a49802a96d4be/notes/project11-degree60-four-faces-no-common-witt-line.md) to K=F₅[y]/(y⁵−y−1), with δ=σ−1 and σy=y+1. Let A=2+3δ and B=1+2δ+4δ², and define the two projected defects:
```
E₁ = δ A u − δ² v − a
E₂ = δ B u − δ²(3+δ) v − b.
```
Each is computable using its own three phase points and the known reference normalization. Indeed expanded in σ, the first uses phases 0,1,2 only, the second phases 0,1,3 only. If that face is collinear then its E vanishes, even if arbitrary ambient corrections are allowed. The converse for an arbitrary packet is not needed.

Multiply the second equation by A and subtract B times the first. Then
```
A E₂ − B E₁ = δ³σ v − (1+3y²).
```
The left side has degree at most two as a polynomial in y, and its quadratic coefficient is exactly −3=2 in F₅, independently of the chosen lift. Consequently the obstruction can be written without a y² basis mark as the constant δ²(AE₂−BE₁)=4. This is invariant under translation y↦y+s. Transporting the named x-eigenvector and normalized trace together with the phase labels gives this exact same test in each slice (renormalizing x by an independent unit only changes the chosen normalization, not vanishing).

## The reading protocol

Both E₁ and E₂ have degree at most three. Writing e_(j,k) for the coefficient of y^k in E_j gives the face-local scalar pair
```
r₁ = e_(1,2)+e_(1,3),    r₂ = 2e_(2,2)+4e_(2,3).
r₂ − r₁ = 2.
```
One read of r₁ names face 012 as failed if r₁≠0, and otherwise names face 013 as failed since r₂=2. This does not reconstruct either defect. Zero reads cannot always name a failed face: each of the two faces has its own all-depth lift. When phase shifted, read the corresponding scalar in the transported coefficient basis. Thus a fixed choice of omitted type and a single scalar per requested line suffice; the other face is named by the known nonzero discrepancy.

One erasure is handled by reading the two scalars. With one wrong reply exactly three probes are needed in this observer, allowing repeats: transform each reply to the common r₁ register and take majority. One can avoid repeated geometric addresses by using the same transported scalar in three distinct Frobenius shifts of the same coherent packet. For the two-read lower bound, choose one actual lift of each of the two faces, so the *only valid output in this pair* differs between these two worlds. On an adaptive tree the adversary can give the first answer of the first world and the second answer of the second world (at the actual second address); the same transcript uses at most one lie in each. This lower bound does not rely on the form of the two query functions.

This is a local error-location test for a supplied chart. It is not a test for whether a larger unramified chart that changes the Frobenius clock might admit a common lift.
