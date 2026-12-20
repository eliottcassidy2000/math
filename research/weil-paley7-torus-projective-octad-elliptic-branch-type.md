# The hidden Paley(7) octad is an elliptic branch-type register

The [hidden-octad calculation](https://github.com/eliottcassidy2000/math/blob/caf136e9309f526acdbdbc64d119fe0058da7ea5/research/weil-paley7-face-code-full-metric-and-hidden-octad.md) and the [affine-cube interpretation](https://github.com/eliottcassidy2000/math/blob/430c966540b81be0f4ff111f82aff4b2fb394e62/research/euclid-paley7-face-code-point-plane-geometry.md#the-eighth-label-realizes-the-full-group-on-the-35-face-coordinates) recover the action of S₈ on face coordinates. The projective version identifies the stabilizer and gives a literal elliptic interpretation of every coordinate of the standard word.

Identify the octad with P¹(F₇)=F₇∪{∞}. A coordinate is a partition into two complementary four-sets. A four-set with cross-ratio λ, after ordering, has branch invariant
```
j(λ) = 256(1−λ+λ²)^3 / (λ²(1−λ)²).
```
This is the usual Legendre invariant, so it is independent of the chosen ordering. The nondegenerate cross-ratios separate into the equianharmonic orbit {3,5}, with j=0, and the harmonic orbit {2,4,6}, with j=1728 in F₇.

**The standard unsigned Paley torus word consists of the 14 partitions whose two blocks both have j=0.** To prove this, normalize the block containing infinity to {∞,0,1,λ} by an affine map. Affine maps preserve whether finite triples are cyclic: a nonsquare multiplier reverses all arrows at once. With 0→1 marked, cyclicity occurs exactly when λ−1 and −λ are nonzero squares, i.e. λ=3,5. The affine group acts transitively on these unordered cyclic triples: swapping 0 and 1 sends λ to 1−λ and exchanges 3,5. For the representative {∞,0,1,3}, the complementary block {2,4,5,6} has ordered cross-ratio 5, so it too is equianharmonic. Complement is a bijection between the 35 blocks containing infinity and the 35 not containing it. It follows that the other 21 partitions are harmonic on both blocks.

Möbius transformations preserve both types. Hence the stabilizer of the standard word in S₈ contains PGL₂(F₇). This is the complete stabilizer: PGL₂(F₇) has size 336 and the word orbit already has size 120 under S₇. Fixing ∞ in that stabilizer gives the affine group of order 42. Fixing the orientation of the original Paley arrows further reduces that group to order 21, precisely the square multipliers and all translations. Thus the 336, 42, and 21 stabilizers distinguish the projective octad, the physical vertex observer, and the signed tournament observer.

In particular the standard word is an exact *j-type* register, not an elliptic signed-trace register. For λ=3,5 the Legendre models y²=x(x−1)(x−λ) have traces +4 and −4, respectively, although the underlying unordered branch type agrees. At λ=2,4,6 the same local count gives trace 0. The sign loss is explicit, not just a comparison of group orders. This is local point counting at F₇ and does not assert any global elliptic conjecture.
