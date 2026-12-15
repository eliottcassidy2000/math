# The first height-two layer in the torsion Smith-area dictionary

Use the [height-graded torsion monoid](https://github.com/eliottcassidy2000/math/blob/a353f0f5b109c459e137d943b07395423a768e8b/research/marked-smith-noncoprime-binary-areas-torsion-semigroups.md) for cyclic binary words. Fix a primitive word with g≥2, so exactly g−1 height-zero classes are absent. Choose a splitting of the height group as Z×C_g. Call the reserved classes of the two required generators at height one R₁, and those at height two R₂. All statements are invariant under a different splitting.

## Deficits below 2g

Let the area deficit be δ<2g. By gap pairing no gaps can occur at height ≥3. A choice A⊂C_g of *present* height-one classes must contain R₁. At height two, the holes may be **any** subset of C_g\((A+A)∪R₂). Indeed the only positive-height sum that can still land at a hole is 1+1. Higher generators are automatically present. Thus the exact primitive count at any such δ is
```
sum over A⊇R₁ of binomial(g−|(A+A)∪R₂|, δ−(g−1)−(g−|A|)).
```
This includes the preceding binomial strip; there are no height-two holes while |A|>g/2, by pigeonhole.

## First height-two deficit and exact multiplicity

The first possible height-two hole needs at least ceil(g/2) holes at height one. Its smallest possible total deficit is δ*=g+ceil(g/2), as long as some witness survives the required generators. At equality there is exactly one height-two hole w. For even g, reflection x↦w−x must have no fixed point and A contains one element from each of its g/2 pairs. For odd g, A avoids its one fixed point and contains one element from each of its (g−1)/2 pairs. These are necessary because A has maximum size subject to A∩(w−A)=∅, and sufficient by the previous classification. Counting with marked generators: discard w in R₂, reflection fixed points in R₁, and cases with two distinct reserved elements in the same pair. Each reserved pair is forced; every other pair gives two choices.

In the interior min(a,b−a)≥3 both reserved sets are empty, and this gives exactly
```
(g/2)·2^(g/2)      if g is even,
g·2^((g−1)/2)      if g is odd
```
additional primitive words at δ*, on top of the height-one-only words. At g=4 this is eight new words at deficit six; at g=5 it is twenty at deficit eight. The formula counts the full marked words, not orbits under group translations or rotation.

This is a counting refinement of the [support at exact period](https://github.com/eliottcassidy2000/math/blob/07bb7d80f07c723d00667ae20d7137448d74bb13/research/marked-smith-binary-all-deficits-at-exact-period.md) and the [first two layers](https://github.com/eliottcassidy2000/math/blob/cda682961b792fe27cfe133929d66a2a3c4998d6/research/marked-smith-noncoprime-binary-torsion-semigroup.md). It uses the same signed-overlap logic as the [folded CRT box atlas](https://github.com/eliottcassidy2000/absolute-shtuka/blob/943b1f51ca171c22e41819b900fa64a31563f316/sources/folded-smith-packet-distance-by-coordinate-coverage.md): joint overlap, not separate cardinalities, decides whether the top hole is possible. No statement about the actual Project 11 quotient.
