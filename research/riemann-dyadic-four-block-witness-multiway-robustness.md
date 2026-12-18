# Buying many dyadic witnesses is a multiway cut

Use the [named four-block census](https://github.com/eliottcassidy2000/math/blob/7f9a6e310470eac4f8bbdfbcd74ffb16814277d5/research/project-zeros-dyadic-seam-four-block-witness-random-graph.md) and the [distance to a second witness](https://github.com/eliottcassidy2000/math/blob/3c2cc1d11066ac7cad38a794b97e8eb3148f2bf5/research/hardy-dyadic-four-block-witness-robustness-mincut.md). Keep the named quarter-turn blocks and the original complementing witness. To buy at least 2^(r−1) witnesses up to inversion, the exact price is four times the minimum weighted r-way cut on the block labels. The weight of a pair is 0,1,2, the number of broken period-two equalities in that pair's four-bit pattern.

After editing, each connected component of the locking graph permits one independent reversal, so at least r components are needed. Coarsen the resulting component partition to exactly r nonempty parts. Every cross-part equality had to be repaired, at four physical flips each. Conversely fix exactly the cross-part equalities of a minimum r-way cut; edits to different bits on different block pairs are independent and preserve the original witness. The argument counts physical edges modulo global complement, which preserves all the equalities.

## Random board: an entire range of multiway cuts is local

The conditioned uniform model has independent Binomial(2,1/2) weights. Write k for the number of blocks and D(v) for weighted degree. With probability 1−exp(−Ω(k)), **simultaneously for every 2≤r≤k/10, every optimal r-way cut consists of r−1 singletons and one large part.** Its exact price on that event is therefore

```
4 min_{|S|=r−1} [ Σ_{v∈S} D(v) − Σ_{{u,v}⊂S} w_uv ].
```

Here the correction subtracts an internal edge once because the degree sum counted it twice, and the singleton-versus-singleton cut counts it once. The formula is not simply the sum of the lowest degrees.

Proof: With the claimed probability all degrees lie between 0.9k and 1.1k, and every cut with one side size in [k/5,4k/5] has weight >0.12k². For the former use binomial tails and a union over k vertices; for the latter the mean is ≥0.16k² and the failure probability for an individual cut is exp(−Ω(k²)), so even 2^k cuts are harmless. These two events do not depend on r. Isolating any r−1 singletons costs ≤1.1k(r−1)<0.11k². If a proposed optimum has no part larger than 4k/5, some union of parts falls in [k/5,4k/5]: either a part is already in the interval or greedily accumulate parts of size less than k/5. The proposed optimum then costs >0.12k², a contradiction. With a part L larger than 4k/5, any smaller part containing more than one vertex can lose a vertex v to L, preserving r. The savings are w(v,L)−w(v,old part minus v), which is greater than 0.5k−0.4k. This again contradicts optimality.

For example the all-ones weight board has exact r-way cut (r−1)(k−r/2); the random formula retains fluctuations missed by that uniform special case. The move is a weighted analogue of the archive's [named boundary exchange](https://github.com/eliottcassidy2000/math/blob/22a21c7f9360c88f1e27055e7f9659ab7c5f7b9e/research/riemann-doubled-two-polarity-apex-recovers-young-boundary.md): aggregate equality is insufficient when edits are charged by named addresses. The range k/10 is a proved sufficient range, not an optimal threshold. This does not search across different block partitions or discard the original witness.
