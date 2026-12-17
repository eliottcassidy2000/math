# An exact projective decoder for deep eta rows with no stored anchor or index

A [coarse bin](https://github.com/eliottcassidy2000/math/blob/4b78f1a5a061dbb8f946158b1c6171d07a869cac/research/gilbreath-eta-coarse-anchor-bits-and-first-row-inverse.md) saves most prime-value bits. [Recovering a scale from a known index](https://github.com/eliottcassidy2000/math/blob/043d93a521e7f7b40f9cd15a07e737ab31b30810/research/gilbreath-eta-indexed-no-prime-value-marks.md) removes them entirely but retains the index. Here neither is supplied. The replacement hypothesis is an explicit **primitive row** and a tighter relative error bound.

Let x be a nonzero vector of nonnegative integers with gcd 1 and coordinates at most K. Its read is Y=s(x+e), with unknown s>0 and ||e||∞≤ε. Among all such primitive input vectors, the sharp uniform uniqueness radius (strict inequality) is
```
K=1: 1/3;    K=2: 1/5;    K≥3: 1/(4K−4).
```
This works for any dimension at least two. It holds even without nonnegativity of Y, but the eta application has nonnegative reads.

## Exact pair threshold

The cones for nonzero x,y intersect iff there is 0<u<1 with |u x_i−(1−u)y_i|≤ε for all i. This is the substitution u=s/(s+t) when s(x+e)=t(y+f); conversely any residual in [−ε,ε] can be realized with each coordinate of e and f opposite. For x_i+y_i>0 intersect the intervals
```
[(y_i−ε)/(x_i+y_i), (y_i+ε)/(x_i+y_i)].
```
Their common intersection condition is exactly
```
ε ≥ max_(i,j) |x_i y_j−x_j y_i|/(x_i+x_j+y_i+y_j).
```
Ignore zero denominators. For ε>0 any nonempty closed intersection here meets (0,1), since all lower endpoints are <1 and all upper endpoints are >0. The ε=0 case for distinct primitive vectors is empty. Two distinct primitive integer vectors cannot be proportional, so some minor is a nonzero integer.

For K≥3, a minor of magnitude at least 2 gives radius at least 1/(2K), sufficient. If a minor has magnitude 1, the four entries cannot total more than 4K−4: put each entry equal to K minus its deficit. With total deficit ≤3, if the two diagonals have equal sums of deficits then both products agree (each diagonal has deficit sum at most 1). If the diagonal deficit sums differ, the determinant has magnitude at least K−1: for difference one the only nontrivial correction comes from deficit pair (1,1), and for differences two or three the correction is at most 2. The formula thus gives the stated lower bound. The primitive pairs (K,K−1) and (K−1,K−2) attain equality. For K=2 a unit minor cannot have total ≥6 (same deficit check with total deficit ≤2), and (2,1),(1,1) attain total 5. For K=1 a unit minor cannot have all four entries one, and (1,0),(1,1) attain total 3. The examples can be padded with zero coordinates. Sharpness is for the noisy common-scale model, not a claim that those exact noise vectors can be produced by primes.

## Use for eta and an implementable decoder

For a collection of cells at one positive depth in the same prime block, let x_i=(D^d p)_i/2, Y_i=24(D^d Q)_i, and s=2(2P+R), where Q(p)=(p²−1)/24 and the block endpoints are P,P+R. The [finite eta perturbation](https://github.com/eliottcassidy2000/math/blob/23b8cbe635ed8cabdc7347ceb5e92bb0fe7efb52/research/gilbreath-eta-square-transform-integer-decoder.md) gives ||Y/s−x||∞≤2^d R²/[16(2P+R)]. Supply K as a bound on the half-heights, but do not supply P,R or s. Whenever the physical data satisfy the noise threshold above and the half-heights are primitive, the entire selected row is identifiable. Gap-weighted bounds can be substituted when they use a single common scale. No claim is made that the primitive condition holds at every prime start or at the prime-2 wall.

For K≥2 and ε below threshold, pick a largest observed coordinate k. It belongs to a largest x-coordinate since 2ε<1. Try x_k=1,…,K and compute every other coordinate by nearest-integer rounding of x_k Y_i/Y_k: its error is ≤2ε<1/2 when Y_i≥0. Check nonnegativity, the gcd, and existence of a single s through the scalar inequalities. This costs O(K) candidate vectors, not K raised to the row length. For K=1, the support is all that must be determined; the interval test also applies. As a small actual case, 101,103,107 produce ordinary gaps 2,4 and 24-scaled eta gaps 408,840, hence x=(1,2) with relative error at most 1/52 for s=416, well below 1/5. The observer need not know the example's scale.

Without the primitive promise the ambiguity is already present at zero noise, for example (1,2) at scale 2 versus (2,4) at scale 1. This is the same distinction as retaining a primitive projective direction instead of an unknown common factor in the [Witt frame height calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/011969cb573bf4adca29d66326259f009cfa82f8/sources/project11-optimal-witt-frame-sharp-crt-height.md), with a different operation and a different invariant.
