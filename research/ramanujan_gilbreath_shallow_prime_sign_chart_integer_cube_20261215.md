# A density-one integer cube in shallow actual-prime sign charts

The [block sieve for early terminal ties](https://github.com/eliottcassidy2000/math/blob/1872730f14c6fcd5a69486edbe1c15201b3a801a/research/nemenyi_gilbreath_terminal_tie_block_sieve_double_depth_20261215.md) reaches depth c loglog X/logloglog X for c<1 at almost every consecutive-prime endpoint. Its rank corollary used c<1/2 because it charged up to D equations at every endpoint whose prime hull was too long. Grouping the long hulls by **coordinate support** avoids that extra factor of D. More strongly, small nonzero margins as well as ties can be excluded on the remaining coordinates, giving simultaneous integer edits instead of just an open real neighborhood.

## Statement

Write ell=loglog X, and consider all primes with values in [X,2X], with the primes outside held fixed. A comparison at gap depth d means the fold at row d+1 of the triangle whose input row consists of the prime labels; d=0 includes adjacent ordering comparisons.

Fix 0≤theta<1 and c<1−theta. Let D=floor(c ell/log ell), and let Q be an even positive integer at most (log X)^theta when theta>0 (for theta=0 any fixed even Q is allowed). Then there is a set S of relative size 1−o(1) among the prime coordinates in [X,2X] with the following property. **Simultaneously and independently change every coordinate in S by 0, +Q or −Q.** All edited labels stay strictly increasing and odd, every comparison sign through gap depth D stays unchanged, including ties, and the entire difference triangle through that depth has exactly the original residues modulo Q. This yields 3^|S| distinct integer tapes in the same shallow marked chart, without asking any edited label to be prime. The affine dimension of the corresponding real sign chart is at least |S|.

## Long hulls pay per coordinate, not per equation

Let K=D+2. Break the index interval into blocks of K consecutive prime labels, with the preceding and following boundary blocks included. Every cell through gap depth D depends on at most K consecutive labels ending at its terminal index. Thus all such cells ending in one block depend only on that block and its predecessor.

Set H=(log X) ell^A, with A>1 chosen so that Ac<1−theta. Call a block bad if the physical span of it and its predecessor exceeds H. These two-block spans overlap each consecutive prime gap at most twice. Their total physical span is O(X); to handle the first and last few endpoints one may instead freeze O(K) boundary indices, leaving all spans inside [X,2X]. There are O(X/H) bad blocks. Freeze their coordinates **and the preceding block's coordinates**. This freezes every comparison ending in a bad block, regardless of how many ties or small margins that block contains. The relative number of frozen coordinates from these blocks is
```
O(K X/H)/(X/log X) = O(K ell^(−A)) = o(1).
```
The initial rank argument charged D equations per bad endpoint; charging the union of supports gives this sharper bound.

## Short hulls: count all dangerously small margins

Take B=Q·2^(D+1), so B=(log X)^(theta+o(1)). A cell at depth d whose absolute height is ≤B is dangerous. On good blocks its hull diameter is ≤H. After fixing the first d gaps, the final gap has at most 2^d preimages of each specified height, by reversing the absolute-value chain. Thus the upper bound in the [uniform block sieve](https://github.com/eliottcassidy2000/math/blob/1872730f14c6fcd5a69486edbe1c15201b3a801a/research/nemenyi_gilbreath_terminal_tie_block_sieve_double_depth_20261215.md) applies with B+1 target heights. In its short-hull notation the count of offset patterns is at most (B+1)(2eH/d)^d for d≥1. The d=0 case uses at most B+1 gap offsets and the very same tuple bound with two sites. The upper sieve uses k=d+2 sites and gives at most X(C k log ell/log X)^k+O(X^1/2) per pattern; the reciprocal-prime estimate is [Mertens's](https://geodesic.mathdoc.fr/item/JRAM_1874__77_148241/). Summing through D, the relative count of dangerous cells is at most
```
exp(−[1−theta−Ac−o(1)] ell)
```
plus negligible sieve remainders, since the number of patterns is X^(o(1)). Freeze every coordinate in the support of each such cell, again including any boundary adjustments. Multiplication of this fraction by K leaves o(1). All dangerous comparisons now depend on fixed labels only.

For every remaining comparison, repeated triangle inequalities bound the difference in its signed pre-absolute value by Q·2^(d+1)≤B: at each difference operation the uniform error can at most double. Its original signed magnitude exceeds B, so its sign cannot change, independently of the choices at all unfrozen coordinates. In particular adjacent ordering stays strict. Because the chosen input perturbations are multiples of Q and the signs agree, residues agree at every affected fold by induction. Frozen supports preserve exact ties as well. This proves the claim without any independence premise about the prime gaps.

## Near the coefficient-one endpoint for a fixed wheel

For fixed Q, the argument also reaches D≤ell/(log ell+η(ell)) where η→∞ can be arbitrarily slow (take η≤log ell without loss). Use
```
H=(log X)·(ell/log ell)·exp(η/2).
```
The bad-block loss is O(exp(−η/2)). In the short-hull exponent the loss per depth is log(H/log X)+loglog ell+O(1)=log ell+η/2+O(1); B adds O(D) to the log count. The combined bound is exp(−ell+D(log ell+η/2+O(1))+O(log ell)), still negligible after accounting for K. This gives both rank and simultaneous integer edits arbitrarily close to the coefficient-one scale from below.

## Boundary

The [exact finite full-sign radius](https://github.com/eliottcassidy2000/math/blob/d228fb180727e70cce985ed14d72633f85e7f2c7/research/ramanujan_gilbreath_last_prime_full_sign_rigidity_20261215.md) can be zero because later ties occur. The present theorem shows that no fixed-depth-near-loglog chart at this scale can by itself be a rigidity certificate even over odd integer tapes, even with an entire modest residue wheel retained. It neither manufactures a different consecutive-prime tape, nor shows all edits preserve the signs at deeper levels, nor proves a wall value. The distinction is exactly the one between a shallow observation and a globally prime witness.
