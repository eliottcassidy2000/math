# The first nonproduct Pascal code has a sharp nearest-neighbor spectrum

Use the [first nonproduct family on the r-cube](https://github.com/eliottcassidy2000/math/blob/f1c9386729f29d38e25152010abff4dcadebca8d/research/littlewood-gilbreath-pascal-first-nonproduct-minimum-support.md), with 2≤j<r. Each coefficient vector has support 3a, where a=2^(j−1), and is marked at the common apex. The **minimum coefficient Hamming distance is a**, over every field. There are exactly
```
binom(r,j−2) binom(r−j+2,2) (2^(r−j)−1)
```
unordered nearest pairs. Their *output* distances are 2^(r−j+1−w), for 1≤w≤r−j, with multiplicity binom(r,j−2) binom(r−j+2,2) binom(r−j,w). This differs from the [aligned product-only code](https://github.com/eliottcassidy2000/math/blob/036f5ebf71f832e4168f438ff9df911d6cff00f7/research/gilbreath-aligned-pascal-optimizer-distance-spectrum.md).

For example r=7,j=3 gives 1,365 vectors, minimum four coefficient edits, and 1,575 nearest pairs. On those pairs the four possible output distances are 16, 8, 4 and 2, with multiplicities 420, 630, 420 and 105. Distances compare marked coefficients or values on a prescribed Boolean collar; they do not give prime frequencies.

## Three cosets, with the common quotient retained

For a marked core S of size j−1 a support consists of three distinct cosets of the coordinate subspace U=2^S, with offsets 0, {u}, T. For a second core V=2^S', let p=|S\S'|=|S'\S|. Two cosets intersect either not at all or in a coset of U∩V of size a/2^p, depending on whether they have the same image in the quotient by U+V. Distinct coset pairs give disjoint intersections. Thus:

* If p=0, distinct coefficient vectors share at most two whole cosets, leaving coefficient distance at least 2a.
* If p≥2, there are at most nine matched coset pairs, leaving coefficient distance at least 6a−18a/2^p≥3a/2.
* If p=1, the three cosets on either side can group only as 1+1+1 or 2+1 in the common quotient. In fact an unshifted coset can share its quotient image with at most one shifted coset: a shifted representative within U+V must be the single swapped bit, since its support avoids its own core. And the two nonzero shifts cannot collide in a nonzero quotient class, since they are disjoint and one is a singleton. Thus there are at most five matched pairs (2·2+1·1), giving overlap at most 5a/2 and distance at least a. Different nonzero field coefficients can increase but cannot decrease that distance.

Equality forces p=1, both quotient groups to have sizes 2+1 with their singleton quotient marks equal, and equal coefficients on the intersection. The two terms outside the zero group must then be the same nonempty monomial W on coordinates outside both cores. Conversely for common core I of size j−2 and two distinct bits b,c outside it, the two polynomials
```
Π_I (1−x_b)(1−x_c−x^W)
Π_I (1−x_c)(1−x_b−x^W)
```
agree on their intersection and differ by ±Π_I x^W (x_b−x_c). This has a nonzero coefficient at each of exactly a positions; evaluating it is nonzero precisely when the I coordinates vanish, every bit in W is one, and b,c disagree. Counting those inputs proves the output formula. Choosing I, the unordered swapped pair, and W is unique for a nearest pair and proves its multiplicity. The construction also checks that the distance formula does not rely on reducing signs modulo two.
