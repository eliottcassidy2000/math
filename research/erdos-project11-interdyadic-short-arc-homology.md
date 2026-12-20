# All intermediate dual caps in the short-arc range

The [dyadic circular-nerve checkpoints](https://github.com/eliottcassidy2000/math/blob/7f2be06ee7b1ee7cebfb5b00db96bfc2cf9f689f/research/project11-hyperbola-dyadic-dual-caps-circular-nerves.md) can be filled in exactly whenever the arcs are shorter than half the circle. Let 2≤k<n/2, let D(B) be the missing-mask dual admitting masks of smallest rotated binary value <B, and let 2^k≤B≤2^(k+1). An odd clock acts by rotations with d vertex orbits. Put
     
    h = max(0, ceil((B−2^k−1)/2)).

The clock-invariant reduced homology of D(B) always has a baseline class in degree 1. If h is odd, it has exactly d additional classes in degree 1+popcount(h−1). If h is even, it has no additional classes. When h=1 the extra classes are also in degree 1. Under Alexander duality these are the complementary primal degree(s) n−3−j for dual degree j. In particular the theorem gives exact folded ranks at every such cap, not merely the dyadic ones.

## Relative chains split by unique endpoint pair

The base D(2^k)=N(n,k−1) contains all masks of span at most k−1. A new mask has a unique clockwise arc of span k with its endpoints both selected: all other circular gaps are at most k, whereas the exterior gap is n−k>k. Rotating just after that exterior gap gives the smallest binary value because it places the highest occupied bit as low as possible. Its value is 2^k+1+2a, where a encodes the selected k−1 interior positions. Thus a<h. Removing either endpoint gives a base face, while removing an interior point stays in the same endpoint-relative block. Therefore the relative chain complex of D(B) modulo its base is the direct sum over the n endpoint arcs of the augmented chain complex on interior masks a<h, shifted up two degrees.

For even h>0 the interior complex is a cone on the low bit, since adding that bit to any mask without it does not leave the cutoff. For odd h>1 it is a cone up through h−2, plus the simplex encoded by h−1, all of whose proper faces are already in the cone. It consequently has one reduced homology class of degree popcount(h−1)−1. The same formula applies at h=1: the only interior face is the empty face, in augmented degree −1. For h=0 there are no relative chains. Each rotation transports a block along with the named interior order, so each surviving group of extra classes has one invariant per endpoint-arc orbit.

## Absolute homology and exact ranks

Both N(n,k−1) and N(n,k) contain the same bounding n-cycle as a homotopy-equivalent subcomplex by Theorem 5.9 of [Adamaszek–Adams–Frick–Peterson–Previte-Johnson](https://arxiv.org/abs/1410.4336). Thus the degree-one base class persists in every intermediate complex: its image at the outer endpoint is nonzero. The connecting maps in the relative sequence are zero, since the only nonzero possible target is this injected degree-one group. Taking odd-clock invariants preserves the short exact sequence over F₂. This proves the count.

For an explicit rank formula, the base has
     
    A_base = (1/u) Σ_(i=0)^(u−1) tr(Z^gcd(n,di))

**excluded** mask orbits, where u=n/d and Z is the zero-run matrix for the base N(n,k−1), forbidding a run of n−k zeros as in the checkpoint count. Exactly d·h of those orbits are added to the dual: there are h interior masks per oriented endpoint arc and the clock acts freely on each arc orbit. Hence the complementary primal chain dimension is A_base−d·h. Subtract total Betti number 1+d·(h mod 2), then divide by two to obtain the folded complement rank.

Example: with k=3 the odd interior cutoffs h=1,3 give respectively d new degree-one classes and d new degree-two classes, with the even h=2,4 returning to the single circle class. With n=12 and a threefold clock, the h=3 cap has five invariant classes split across two degrees; no dyadic checkpoint detects that mixed-degree cap. These are finite dual mask complexes, not integral descent.
