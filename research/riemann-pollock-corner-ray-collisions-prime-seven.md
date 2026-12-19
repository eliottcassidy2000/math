# Prime 7 explains every persistent duplicate ray in the Pollock corner

In the [linear corner window](https://github.com/eliottcassidy2000/math/blob/71693cb93e65b897cb40887a11415d9b12801cc6/research/euler-pollock-linear-corner-fence-distinct-terms.md), write d=a−|x| and e=3a−|y|. For fixed d,e, the gap from the geometric ceiling is the affine ray
`28a²−Q=2a(d+9e)−d²−3e²`.
For sufficiently large a, fixed d,e give four distinct nonzero tetrahedral terms iff d,e≥2, d≠e, and d≡e mod 2.

**All persistent duplicates.** Two distinct allowed pairs give the same ray iff, up to swapping the pair order, they have the form
`(h+9j,3h+13j), (h,3h+14j)` with h≥2 and j≥1. No ray has a third pair.

Proof: same slope forces the second pair to be (d−9j,e+j) for some j≥1. Same intercept is exactly j(18d−6e−84j)=0. Put h=d−9j. This yields the parametrization, and conversely the pairs have valid parity and distinct distances. For fixed slope, the intercept is quadratic in e, so no ray is tripled. The shared slope is 56h+252j, with first slope 364 at h=2,j=1. The first two pairs are (11,19) and (2,20), giving the identical norm `Q=28a²−364a+1204` for all a≥12 where the corresponding four-index packets are valid (once large enough for both quartets to have mutually distinct internal indices).

**Eisenstein explanation.** Put u=√−3. Reflection across the corner line of (1,3) acts on x+yu by conjugating and multiplying by
`(1+3u)/(1−3u) = (−13+3u)/14`.
It fixes the corner a(1,3) and swaps the two distance pairs exactly. This multiplier is the single-prime transfer at 7 in the [49/91 packet](https://github.com/eliottcassidy2000/math/blob/ad5e57ee3333d303d5bb5567c6992a6733f2dfc1/research/pollock-split-prime-hexagonal-positivity-49-91.md), now followed by conjugation. Thus a norm collision persistent in the center parameter is not a coincidental repeated integer: it comes from the split prime singled out by the corner direction. Rays of unequal slope can meet only at one center, so the classification is exact for any fixed finite slope bank after a finite cutoff.
