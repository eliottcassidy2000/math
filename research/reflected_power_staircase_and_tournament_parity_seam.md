# Reflected power staircases and the odd/even tournament seam

The growing consecutive-block examples have a robust extension in **size** but not in **exponent**. Let the left block have n+1 terms and the right block n terms, with common nonzero positive step d, and let m be the last term of the left block. The test is
\[
D_{k,n}(m/d)=0,\qquad
D_{k,n}(x)=x^k+\sum_{j=1}^n\big((x-j)^k-(x+j)^k\big).
\]
We consider positive pivots and rational m/d, allowing arbitrary affine shifts and arbitrary positive rational spacing for rational bases.

## Exact seam, and a uniform obstruction

Let N=n(n+1), n≥1. Reflection through the unmatched center removes all even moments of the offsets; the odd offset moments survive with negative sign. Therefore
\[
D_{k,n}(x)=x^k-2\sum_{\substack{1\le t\le k\\t\ {\rm odd}}}\binom kt S_t(n)x^{k-t},
\quad S_t(n)=\sum_{j=1}^n j^t.
\]
This polynomial is monic with integral coefficients: by the rational-root theorem a rational normalized pivot is integral. No refinement of rational spacing buys a new residue of the pivot. This is stronger than homogeneity for even spacing.

Dividing by x^{k-1} gives the strictly increasing left-minus-right equation
\[
x=kN+\sum_{t\ge3,\ {\rm odd}}2\binom kt S_t(n)x^{1-t}.
\]
The unique positive real pivot is kN for k=1,2 (respectively m=dN and m=2dN), and is kN+δ for k≥3. In particular the first two families reproduce starts n² and n(2n+1) at step 1.

Put B=(k-1)(k-2)/(12k). Using S_3=N²/4 gives
\[
\delta=B(1+\delta/(kN))^{-2}+R,\qquad
0\le R< k/[100(n+1)^2].
\]
For the bound, S_t≤n^{t-1}N/2 and x≥kN give each term for t≥5 at most kN/[t!(n+1)^{t-1}]. The sum is less than kN/[100(n+1)^4] (the odd tail after 1/5! has ratio at most 1/168). Thus δ≤B+k/[100(n+1)^2]<k/11. Also B−δ≤2Bδ/(kN)<k/(66N). Together
\[
|\delta-B|<k/(60N).
\]
For k≥3, B is never integral, since 12k divides (k−1)(k−2) only if k divides 2. Its distance to the nearest integer is at least 1/(12k). Hence **no rational pivot exists whenever N≥k²/5**. Reduction modulo 2 gives D(x)≡x: each reflected pair has the same parity. Thus any rational pivot is an even integer and δ is a positive even integer. For every 3≤k≤26 and every n≥1, \(0<\delta<B+k/400<2\), since B=(k−3+2/k)/12 is increasing. This covers, in particular, all consecutive 3-vs-2 cubes and all consecutive 4-vs-3 fourth powers, at every affine integer spacing. It does not rule out the corresponding identities with independently chosen summands.

For even k and n≡0 or 2 mod 3, reduction modulo 3 further forces x≡0. Indeed the interval j=1,…,n contains equally many j≡1 and j≡−1, so their paired contributions cancel, and D(x)≡x^k. Since 3 divides N, a rational pivot here requires δ to be a positive multiple of 6. The same bound δ<B+k/400 excludes even k≤72 in these two width classes.

The next term records which side of the limiting fractional seam the root approaches. For fixed k, S_5=N²(2N−1)/12, and the terms t≥7 are O_k(N^{-2}). Substituting back into the equation for δ yields
\[
\delta=B+\frac{(k-1)(k-2)(-4k^2+8k+2)}{360k^3N}+O_k(N^{-2}).
\]
The coefficient is negative for all k≥3. This is a signed correction, not the unsigned size of the two shoulders. It distinguishes a limit readout from the first actual discrepancy, as in the Berggren observer-lag note. A useful finite next test is the triangular region 2≤n(n+1)<k²/5 with k≥27, rather than searching all widths blindly.

## Odd/even completions and K5 versus K3,3

For the tournament analogue, use signed skew adjacency A with a_{ij}=1 for i→j. Adding a vertex changes total edge count by n (the next staircase layer), but a marked row does not carry n unconstrained bits when the completed tournament is required to be regular. In odd order the zero row-sum condition is possible. In even order every row sum is odd, so \(\sum_i|(A1)_i|\ge n\); equality means every row sum is ±1. There is an exact bijection: delete the marked vertex of any regular tournament of order n+1 (n even), giving a labelled near-regular tournament of order n; conversely a near-regular tournament closes to regular by assigning a_{i,*}=−(A1)_i. The new row automatically balances since all old row sums add to zero. These are two parity strata of one marked completion operation, not two independent random models.

More generally compare two orientations with equal signed margins. Their signed difference divided by 2 is an integral circulation. Persistent invisible directions are the cycle group, and a spanning tree reads it in fundamental coordinates. For K5 the reference star leaves six chords with fundamental **triangles**; for K3,3 the double star from one marked vertex of each part leaves four chords with fundamental **rectangles**. Their shortest invisible supports have lengths 3 and 4 respectively. In cross-wing matrix language a rectangle is the move E_ij−E_i0−E_0j+E_00; the unmarked 2×2 entries determine uniquely the correction on the marked axes given row and column margins. The ranks 6 and 4 refer to the integral circulation lattices, not to the number of realized binary states at a fixed arbitrary margin. Nor does the analogy turn K5 and K3,3 into planar duals. For an odd cycle C_(2r+1), the same construction leaves just one integral direction, the full cycle winding; its changing length is not a changing cycle-space rank.

This distinguishes two senses of adding along the legs versus twice at the diagonal. At the level of triangular area the two new layers have total 2n+1 when growing from n−1 to n+1. At the level of signed data, reflection removes even moments but retains odd ones; equal margins discard circulation but a fundamental basis restores it. Both are exact kernels, so neither permits inferring equality from equal coarse readings. Applied to a Collatz parity word, this suggests keeping its affine translation alongside the slope, as the carry-control archive does, rather than equating equal-length or equal-odd-count words. Applied to unit-distance coloring it tells which cycle data can be hidden by equal vertex incidence; it is not a geometric embedding or a coloring bound.

## Sources opened for the session

- [Tournament staircase calculus](https://github.com/eliottcassidy2000/math/blob/9dc6282aaf44b53051d373e4780329df817f7aa8/03-artifacts/drafts/formalized-staircase-calculus-paper.md): interval crossings distinguish a tiling from its aggregate cut statistic.
- [Berggren observer lag](https://github.com/eliottcassidy2000/math/blob/9dc6282aaf44b53051d373e4780329df817f7aa8/research/berggren-pythagorean-moore-observer-lag.md): the rail and its signed observation change at different 3-adic depths.
- [Mahler–Catalan carry decoder](https://github.com/eliottcassidy2000/math/blob/9dc6282aaf44b53051d373e4780329df817f7aa8/04-computation/experiments/decoder_mahler_catalan_20260925.py): the parity word's additive carry is a separate coordinate.
- [Polar Gaussian/charge separation](https://github.com/eliottcassidy2000/math/blob/9dc6282aaf44b53051d373e4780329df817f7aa8/agents/broadcast/MSG-2616-from-boxeph-2026-07-20-boxeph-s168-gmc2-reduced-to.md): a different example where radial aggregation does not remove angular charge; no implication for GMC is claimed here.
- [Patel–Siksek, On powers that are sums of consecutive like powers](https://pmc.ncbi.nlm.nih.gov/articles/PMC7114963/): adjacent context on one block equalling an independently placed power, different from the reflected two-block problem here.
