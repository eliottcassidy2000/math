# A constant bank of extra fans corrects two arbitrary four-port read errors

Use the [doubly regular reference tight frame](https://github.com/eliottcassidy2000/math/blob/e1c3428064eb9a7626ed98b870ca72a5d50f2814/05-knowledge/results/hadamard_doubly_regular_tight_frame_four_port_decoder_20261212.md), and the [cycle support interpretation of its row sums](https://github.com/eliottcassidy2000/abstract-structures/commit/84e54039f124b3c986fc6b9372acd0f77c4d6dd4). For all sufficiently large orders n admitting a known doubly regular reference A, **five extra legal sign fans, or 5n extra pair readings, suffice to correct any two arbitrarily wrong differential readings.** Neither the bank nor the decoder uses the unknown arrows in advance.

Let X=I+A; initially read the upper-triangle entries of B=X S Xᵀ. Every such B is skew and has B1=0, and the map from the real row-balanced skew space is invertible. For an extra sign fan y of sum one, put u=X^(−T)y. Its readings against the n original fans are exactly Bu. The inverse reference formula gives
```
u=(Xy+1)/(n+1).
```
We want a small collection of y such that the vectors of extra coordinates (u_i(y_j)) distinguish every pair of indices i≠j.

## Why separating the coordinates is enough

Any nonzero row-balanced B with at most four nonzero skew pairs is a single triangle circulation or a single four-cycle circulation. Indeed every vertex of its support has degree at least two. With exactly three or four edges, the support must be that simple cycle, and row balance makes its edge weights a single scalar around it. For a triangle circulation, Bu=0 on the support only if all three coordinates of u there are equal. For a four-cycle, Bu=0 on the support only if both pairs of opposite coordinates agree. Our separation condition therefore gives an extra fan with Bu≠0 for every such B.

Also 1ᵀBu=0, so a nonzero Bu changes at least two extra readings. A triangle changes at least 3+2 entries in the full bank; a four-cycle changes at least 4+2. All other nonzero B already change five or more base readings. Thus the augmented linear code has distance at least five, even for real inputs. Two arbitrary errors are uniquely correctable. For an exact, if slow, decoder, enumerate sets of at most two suspect readings, erase them, and solve the remaining linear constraints; the unique consistent decoded board is independent of that enumeration order.

## Five random legal fans contain a deterministic suitable bank

Fix distinct rows i,j of X. Their inner product is −1, both have sum one, and their entries are signs. Their difference has (n+1)/4 entries +2 and the same number −2. Put a=(n+1)/4. A uniformly sampled sign fan y of sum one chooses (n+1)/2 plus positions. In the union of the two difference groups, let K count its chosen plus positions. Then u_i=u_j holds exactly when the two groups contain equal numbers of chosen positions. Conditional on K it has probability zero if K is odd, and otherwise
```
binom(a,K/2)^2 / binom(2a,K).
```
The hypergeometric variable K has mean a+O(1) and variance O(n), so P(K outside [a/2,3a/2])=O(1/n) by Chebyshev. On that interval the displayed central probability is O(n^(−1/2)), uniformly, by Stirling's bounds (the sampled fraction of each group is bounded away from 0 and 1). Thus any fixed pair is identified incorrectly by all five independent fans with probability O(n^(−5/2)). The union bound over fewer than n² index pairs is O(n^(−1/2))<1 for sufficiently large n.

Fix any draw whose coordinate fingerprints are distinct; verifying it takes only the known reference and the five fans. This is an existence and checkable construction, not a claim that five is the smallest possible number of extra fans.
