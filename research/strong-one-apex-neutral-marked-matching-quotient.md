# Neutral one-apex flips: a matching before forgetting the apex

Take an ordered transitive shore of length L≥5 and an apex x. A bit is 1 when x beats its shore vertex. Restrict to strong words (first bit 1, last 0). Consider neutral single **apex-contact** flips: reverse one interior contact preserving the number H of Hamilton paths. Ignore isolated vertices when describing the neutral graph. We classify its quotient by ordinary tournament isomorphism, not by converse. This is not a classification of neutral flips that are only shore-edge moves in every marking.

* If L=2t+1, the quotient is a matching with 2^t−2 edges. Exactly 2^(t−1) edges are fixed setwise by converse, which exchanges their ends; all other edges lie in converse pairs.
* If L=2t+2, the two marked edges form a matching but their quotient is a single three-class path. Its center has two valid apices, is self-converse, and its two neighbors are each other's converses.

## Marked edge calculation

The [staircase path identity](https://github.com/eliottcassidy2000/math/blob/3fbac8dfe841b49adaca7cf2f8b0f1ff2c73e865/research/chan-pak-one-apex-opposite-H-palette-staircase.md) gives H=2 plus the number of adjacent 01 occurrences plus the sum, over each 1 before 0, of 2^(distance−1). For an interior zero being flipped to one, let P read the prefix as a binary integer in the ordinary order and Z read the suffix in reverse-complement order. The weighted inversions change by Z−P. The adjacent 01 change is 1 minus the last prefix bit minus the first suffix bit. Thus the flip is neutral precisely when ceil(P/2)=ceil(Z/2). The count is for unoriented edges since each can be tested at its zero endpoint.

For a half of length j the attainable ceilings run from 2^(j−2) to 2^(j−1) when j≥2; at j=1 the sole ceiling is 1. The two halves must differ in length by at most one. For odd L there is one candidate position. Among t-bit integers starting with 1, the two endpoint ceiling bins have size one and all others size two. The ordered matches count 2^t−2 and the diagonal matches P=Z count 2^(t−1). Reverse-complement interchanges P and Z and toggles the middle bit, giving exactly the stated converse pairing.

For even L the shorter half must attain its maximum and the longer its minimum, both uniquely. The two marked neutral edges are
    1^t * 1^t 0    and    1 0^t * 0^t ,
where * may independently be 0 or 1 on its respective edge, and the four words are distinct for t≥2.

## Exactly where forgetting the apex identifies words

Every directed triangle contains x, and its two shore sites are precisely an inverted 10 pair. A second apex, meaning a vertex whose deletion leaves a transitive tournament, must therefore lie in every inverted pair. In particular it is the first or last shore site. For the first site to qualify the suffix must have no 10 pair; since it ends in 0, it consists of zeros. Similarly the last site qualifies only when the prefix consists of ones. These are exactly the two presentations 10^(L−1) and 1^(L−1)0 of the same one-return tournament. Removing the alternate apex makes the other word literally: the old apex becomes a sink at one end of the new shore, or a source at the other. All other words have a unique apex, and its complement has a unique transitive order, so there are no further class identifications. In the even case these two words are one endpoint on each of the two marked neutral edges, producing the three-class path. In the odd case neither satisfies the neutral equation because its two halves attain different extreme ceilings.

Thus two neutral contacts at the same **marked** apex remain impossible here. The apparent pair at the even-shore quotient center comes from using different apex markings. One may not insert that pair into a one-chart mixed-flip formula.

Direct replay tested 98,300 oriented candidate contacts on 16,376 words, L=5–15, and independently checked the Hamilton counts of all 248 words at L=5–9 by subset-ending-vertex DP.

Archive links: [opposite staircase order](https://github.com/eliottcassidy2000/math/blob/3fbac8dfe841b49adaca7cf2f8b0f1ff2c73e865/research/chan-pak-one-apex-opposite-H-palette-staircase.md#L3-L17) supplies the exact path formula; [polynomial aliases](https://github.com/eliottcassidy2000/math/blob/3fbac8dfe841b49adaca7cf2f8b0f1ff2c73e865/research/euclid-chanpak-one-apex-hamilton-palette-polynomial-infinite-aliases.md#L16-L26) use disjoint inverted pairs to certify an apex, whereas here the full intersection controls every marking; [complement-reversal audit](https://github.com/eliottcassidy2000/math/blob/3fbac8dfe841b49adaca7cf2f8b0f1ff2c73e865/05-knowledge/results/feedback_word_hamilton_spectrum_20261020/density-audit/AUDIT.md#L12-L24) cautions against counting presentations as classes.
