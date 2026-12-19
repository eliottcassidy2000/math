# Projective determinant energy: tight frames suffice, outliers need not be excluded

**PROVED for tight integral charts.** The [bounded-frame log-HLS bound](https://github.com/eliottcassidy2000/math/blob/158231bde1c9af57ebef122301cac05a30a246df/research/erdos-absolute-shtuka-projective-compact-cloud-log-hls-sharp.md), independently established for the compact branch in [Hadamard's continuum proof](https://github.com/eliottcassidy2000/math/blob/b376294ab464faff98a6c11f0321ce984466840a/research/absolute-shtuka-projective-continuum-disk-optimality.md), can tolerate escaping points. It suffices that for every ε>0 some C=C(ε) puts at least (1−ε)N of the directions inside a C√N disk by an integral unimodular frame, for every sufficiently large N. The frame can depend on N and on ε. There is no bound on the size, shape, or determinant contribution of the other points. Under this condition the liminf of the normalized log product is at least log(π/6)−1.

## A cutoff-independent cross bound

Fix C≥1, apply the frame and let A be all points inside that disk and B all remaining points. For one u∈B and 0<t≤1, the number of v∈A satisfying |det(u,v)|≤tN is at most
```
K(tN+C√N+1)
```
with an absolute K. Indeed the strip's half-width is tN/|u|≤t√N/C and its length inside the disk is at most 2C√N. Count lattice sites by thickening with unit squares, giving area O(tN) and boundary O(C√N), with absolute implied constants. In particular the coefficient on tN is **independent of C**. All pair determinants are nonzero integers, so layer-cake integration from t=1 down to 1/N shows
```
sum_(v∈A) [−log(|det(u,v)|/N)]_+ ≤ K'(N+(C√N+1)log N).
```
Thus the cross pairs alone cost at worst O(|B|/N)+o_C(1) at the N² scale. This uses no control on the escape length of u.

## Outliers paired with each other

The [balanced local determinant lower bound](https://github.com/eliottcassidy2000/math/blob/main/research/absolute-shtuka-balanced-local-product-second-order-constant.md) gives an absolute C₀ with log M_k ≥ (k²/2)(log k−C₀), for every k≥2 after increasing C₀ to cover small sizes. Apply it just to B. Writing β=|B|/N, the B–B contribution after subtracting log N *per unordered pair* is ≥β²(log β−C₀) at the scale 2/N²; the positive missing-diagonal term may be discarded. The cases |B|=0,1 have zero B–B contribution. Therefore the possible negative effect is O(β² log(1/β)+β²), not O(β² log N).

On A, let α=1−β and n=|A|. When α≥1−ε with ε<1/2, its points are in a fixed multiple of √n. Apply the bounded-frame bound (or pass to a subsequence with α convergent) and change the log scale from n to N. The A–A contribution is ≥α²(log α+log(π/6)−1)−o_C(1). For all three pair groups together,
```
liminf ≥ α²(log α + log(π/6)−1)
        − O(β) + β²(log β−C₀)
```
along any subsequence with those limiting fractions. The O(β) constant is absolute, so first fixing C(ε) and then sending ε to zero proves the claim. The use of the arithmetic local bound on the discarded group is essential: the pointwise integer lower bound alone leaves an uncontrolled β² log N term. This is the [sparse-exception charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md) idea used at the pair level, with a separate density argument for the remaining compact part.

An unrestricted improving subsequence would therefore have to fail **tightness**, not merely contain a very long vector in every frame. At any fixed C it must retain a positive fraction outside the C√N disk in every unimodular chart along that subsequence. This still allows genuinely thin families, and does not establish the unrestricted coefficient.
