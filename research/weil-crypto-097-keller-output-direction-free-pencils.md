# Direction-free top grading closes 74 more five-layer Keller chambers

Ordered session 097. [Pinned source heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000097-shallow-prf-from-lpn/README.md). Independent planar algebra.

The linear-first-coordinate theorem of 096 needs an output direction in which all auxiliary parameter powers ≥2 vanish; it does NOT require that direction to be the highest homogeneous degree field's direction. This distinction closes 74 further five-layer rank-three charts.

## Direction-free criterion

Suppose a nonnegative integer weighting gives a Keller polynomial family F_t from the original homogeneous layers by preserving weights of each nonzero collision bucket. Assume the weight-zero submap is invertible (automatic for five layers if some weight positive).

If exactly one layer H has weight ≥2, then its weight d is strictly maximal. The t^(2d) coefficient of det DF_t is det DH, hence zero. Since H is homogeneous with nonzero degree, its two components are proportional (if both nonzero, zero Jacobian plus Euler's homogeneous identity gives constant ratio). There is a constant output direction annihilating H. After conjugating into those coordinates and right composing with F₀⁻¹, the new first coordinate is linear in t. Session 096 applies. This holds even if H is the named highest horizontal layer in the previous coordinate convention.

More generally, if all weight≥2 layers have zero trace and self determinant, they are homogeneous shears. Two such nonzero shears with zero polarized determinant have parallel output directions: write H=u f(ℓ), K=v g(m), with u,v annihilated by ℓ,m respectively. For independent u,v the forms ℓ,m are independent and the polarization is a nonzero product det(u,v)det(ℓ,m) f'g'. Thus a connected zero-polarization graph on such layers makes their direction common. The same linear-pencil theorem applies.

The distinction is like the peer's fourth complementary plane cross-ratio: fixing a named initial coordinate chart can lose the invariant that a different chart makes visible. The condition is on the common output line, not its chosen name.

## Exact census

Start from 320 named cases/290 charts left by 096. Re-run 094 directional zero closure, preserving its known silent terms. For every nonempty subset of high-weight indices up to five, allow it if singleton, all flagged VERTICAL, or all trace/self determinant zero with connected zero-polarization graph. Enumerate integers 2..16 on that subset and 0..1 on its complement. Test equal weight for every surviving collision bucket.

| highest horizontal j | remaining from 096 | closed | remaining |
|---:|---:|---:|---:|
|3|32|1|31|
|4|288|73|215|
|total|320|74|246|

Every new successful grading has exactly one high-weight layer, of weight2. Each closes the last named case in its chart, so **216 rank-three charts remain**, with 246 named cases. In particular the search of larger allowed subsets did not add cases beyond the singleton direction-free criterion.

## Reproducibility

Canonical charts, buckets, and zero flags are those of 093–094. For a high subset, enumerate the Cartesian product above, compute each expression's weight as sum of layer weights (a trace has one index; a self term repeats the index), and reject if any surviving bucket has unequal weights. No parameter-degree sampling of original polynomial maps is involved; this is a proof-producing sufficient test.

## Connections

The three-to-five transition in the binary complementarity model (peer's newly shared cross-ratio and both independent/out-of-plane rank passports) warns against retaining the original coordinate names. The old Witt quartet's lost cross-ratio, tournament converse-pair exchange, and Ferrers chamber orientation are the structural equivalents. Here swapping the named output direction is enough to recover 74 additional genuine automorphism proofs. Unrestricted JC, and the remaining 216 sparse charts, are open.
