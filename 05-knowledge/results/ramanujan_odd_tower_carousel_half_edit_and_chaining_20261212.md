# Random balanced odd towers differ from every carousel on half the arcs

For a fixed regular seed, let A_N be the sign matrix of the uniform legal pair-growth tournament at odd order N. Let C_N be the regular circular sign matrix, and let P range over all vertex reorderings. **Almost surely, eventually,**
```
min_P d_edit(A_N, P C_N P^t) = binom(N,2)/2 - O(N^(3/2)).
```
The absolute error bound holds uniformly for every P. The same proof works if the orientation inside each inserted pair is fixed in advance or is independently and uniformly chosen. Here edit means individual arc disagreements after relabeling, not distance along legal apex reversals. This sharpens the [one-rectangle lower bound](https://github.com/eliottcassidy2000/math/blob/6823b9153f88ab1e3ac415257871e7d10dc53fff/05-knowledge/results/nemenyi_balanced_odd_tower_sharp_spectral_and_flip_separation_20261212.md) to the limiting constant.

## Exact deterministic comparison from spectral norm

Every regular circular board of odd order is the carousel: every point beats a contiguous block of the next (N-1)/2 points in angular order. The finite [circulant diagonalization](https://ee.stanford.edu/~gray/toeplitz.pdf#page=32) gives eigenvalues i times
```
(cos(pi*k/N)-(-1)^k)/sin(pi*k/N), k=1,...,N-1,
```
by summing the two opposite half-circle arcs; the k=0 mode is zero. For odd k this is cot(pi*k/(2N)); for even k it is -tan(pi*k/(2N)). Pair k with N-k. From cot(x)<=1/x and the odd harmonic sum, the nuclear norm is (2/pi)N log N+O(N), the lower asymptotic following because cot(x)-1/x is bounded on (0,pi/2]. Therefore for **any** board A and every P,
```
|d_edit(A, P C_N P^t) - binom(N,2)/2|
    <= (1/4)||A||_op ||C_N||_*
    = O(||A||_op N log N).
```
Indeed each unordered pair is counted twice in the Frobenius scalar product; an agreement gives +2 and a disagreement -2. The scalar product is bounded by nuclear/operator duality, or by expanding in an orthonormal eigenbasis of the reordered carousel. This already shows half the arcs for every family with operator norm O(sqrt(N)). The logarithm is not needed for uniform balanced growth, as follows.

## A short chaining proof for the actual growth law

Use upper-triangular entries as deterministic linear-functionals coefficients. At each birth stage the old-to-first signs form a uniform odd slice with sum plus or minus one, and the signs to the second vertex are their negatives. If the pair orientation is fixed, the [balanced sign draw](https://github.com/eliottcassidy2000/math/blob/6823b9153f88ab1e3ac415257871e7d10dc53fff/05-knowledge/results/nemenyi_balanced_odd_tower_sharp_spectral_and_flip_separation_20261212.md) gives a uniform moment bound with coefficient-square budget: sample one unmatched sign and then independent fair opposite signs in pairs. If pair orientation is random, instead include one dummy in a matching of all old positions plus the dummy. Opposite fair signs sum to zero and the dummy sign fixes the internal arc. The mean-centered linear read of a deterministic coefficient bank B is subgaussian with variance proxy at most an absolute constant times ||B||_F² in either case. For clarity, the coefficient for one old position is a difference of the two corresponding arc coefficients, whose square is at most twice the sum of squares; conditioned on a pairing, sum of squared pair differences increases this bound by at most another factor two. The one unmatched contribution in the fixed case uses [Hoeffding's bounded-variable bound, Lemma 1](https://www.cs.rpi.edu/academics/courses/spring06/random/hoefding.pdf#page=3). Choices at distinct birth stages are independent. The fixed seed and fixed internal pair arcs contribute O(N) to any uncentered signed carousel comparison; the mean cross-stage part does too, since each stage has entries of magnitude 1/(number of old positions).

Now approximate a cyclic reorder by grouping positions into successive blocks of width ceil(N/2^j), and canonicalize each block by sorting its labels. There are at most (2^j)^N possible canonical orders. Any two orders that differ only by this within-block sorting have signed matrices at Frobenius distance O(N/2^(j/2)): each vertex moves at most the block width, and its orientation can change only for vertices within twice that width of its two cyclic comparison boundaries, at its own location and at the far half-circle. This uniform estimate also holds for the discrepancy in going from level j−1 to level j, by comparing both approximants to the actual order. The final level, at j=ceil(log2 N), is the actual order.

There are exp(O(N j)) distinct pairs of successive approximants at each level. Apply the coefficient-bank bound to each difference with threshold K N^(3/2) sqrt(j+1) / 2^(j/2). For an absolute K sufficiently large, the union failure probability is at most exp(−cN(j+1)). The single coarse bank also satisfies a bound of order N^(3/2) with summable failure probability. Summing levels works because sum sqrt(j+1) / 2^(j/2) converges; summing failure probabilities over N and applying Borel–Cantelli makes the result almost sure. Hence all absolute centered carousel comparisons are O(N^(3/2)) simultaneously. The mean contribution O(N) is smaller. The relabeling average distance is exactly binom(N,2)/2 for every original board, so the best alignment is no worse than that average. No lower bound matching the N^(3/2) improvement is asserted.

## Dictionary boundary

The [archived marked two-sheet flip cover](https://github.com/eliottcassidy2000/math/blob/19d7ce819733dbf4025359ac3f6ba07a45d78098/05-knowledge/results/chanpak_hadwiger_planar_folds_20261122/LABEL-COVER.md) tracks how relabeling changes parity along a legal move. Here the cyclic-order metric is approximated at multiple scales before minimizing over all relabelings. The margin conditioning is encoded by paired signs, not by pretending the tournament entries are independently sampled. The agreement result concerns finite labeled-distance comparisons after optimization; it does not identify countable limits or replace the legal apex-flip metric.
