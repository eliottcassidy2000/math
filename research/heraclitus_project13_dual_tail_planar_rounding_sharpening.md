# Project 13 dual-tail rounding: solve the last two coordinates as one lattice

The original proof can retain its tail dimensions instead of replacing every one by the ambient rank. It can also round the last two coordinates *jointly*. That gives a sharp planar terminal bound and a strictly smaller local constant in the fractional-ideal approximation.

## Original ledger

- [P.M64966:96–200](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-13/src/P/M64966.lean#L96-L200), w140049, applies the projected reducedness inequality on an interval; [P.M64966:225–327](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-13/src/P/M64966.lean#L225-L327), w769819, builds a short dual vector on the tail. In [w369410, lines 335–372](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-13/src/P/M64966.lean#L335-L372), multiplying the bounds gives ‖b_i*‖≤(d−i)ρ **before the last relaxation** to dρ. This is the source edge explained by [reading edition #1049](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/commit/a3533231241032c611d22c367eb952df44f6d00c).
- [P.M77753:199–264](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-13/src/P/M77753.lean#L199-L264), w601958 and w727359, accumulates squared lengths by successive orthogonal nearest-integer steps, at most one quarter of each squared Gram–Schmidt length. [w674381, lines 275–303](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-13/src/P/M77753.lean#L275-L303), uses dρ for every coordinate to get d√dρ/2. The sharper tail lengths already give ρ√(Σ_{m=1}^d m²)/2 with the same procedure.
- [P.M77753:355–417](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-13/src/P/M77753.lean#L355-L417), v986975, instantiates ρ=exp(l)/√d in the fractional-ideal proof and bounds every place by its weight times the mixed-embedding norm. All geometry below takes place in that Euclidean norm; it changes neither ideal nor place weights.

## Exact terminal plane

For a rank-two Euclidean lattice Λ, write μ for its covering radius and λ₁ for its shortest-vector length. Then
```
μ(Λ) λ₁(Λ*) ≤ 1/√2,
```
with equality at a square lattice. Here is a proof that uses only the terminal plane, not a global transference theorem.

Take a shortest primitive vector (a,0) and a second basis vector (ta,b) after integer subtraction, sign and orientation choices, with 0≤t≤1/2 and b>0. The latter vector has length at least a, so b²≥a²(1−t²). Rotation by 90° sends Λ divided by its covolume ab onto Λ*; in coordinates it sends the two basis vectors to a dual basis with order and sign exchanged. Consequently λ₁(Λ*)=1/b.

Split its fundamental parallelogram along the segment joining the two basis vectors. The triangles have the same circumradius R. Every point of a triangle is within R of at least one vertex, since the barycentric mean of the squared distances to vertices is R² minus the squared distance to the circumcenter. Therefore μ≤R. With z=a²/b², the triangle formula gives
```
R²/b² = (1+t²z)(1+(1−t)²z)/4
      ≤ 1/[2(1−t)(1+t)²] ≤ 1/2.
```
The first inequality uses z≤1/(1−t²); the second uses (1−t)(1+t)²=1+t(1−t−t²)≥1 on [0,1/2]. The square has μ=b/√2, so the constant cannot be improved under only the planar dual-minimum hypothesis.

## Put the plane back into the original rounding argument

Project orthogonally off the span of the first d−2 basis vectors. The last two projected basis vectors generate a rank-two lattice; any dual vector there pairs integrally with the entire original lattice, and pairs to zero with the first d−2 basis vectors. Thus the projected two-dimensional dual minimum is at least 1/ρ under the source hypothesis. First choose a nearest point in this projected lattice with error at most ρ/√2, and lift its two integer coordinates to the original lattice. The remaining orthogonal component can be rounded within the rank-(d−2) sublattice. Its Gram–Schmidt lengths are unchanged, and the original tail estimate (not its relaxed bound) supplies mρ for m=d,d−1,…,3. The two errors are orthogonal.

For d≥2 this gives the sharpened covering bound
```
(ρ/2) √(2 + Σ_{m=3}^d m²) = (ρ/2) √(d(d+1)(2d+1)/6 − 3).
```
Rank one remains ρ/2. In the declaration v986975 this replaces d·exp(l)/2 by exp(l)/(2√d) times the displayed square root for d≥2. In degree two the multiplier is exactly exp(l)/2 rather than exp(l); the worst planar lattice constant is justified independently. The improvement is to the local embedding envelope, not to any uninspected downstream height threshold or to shtuka descent. This note proves the modification mathematically and traces its inputs in the original archive; it does not report a Lean rebuild.
