# Two-thirds directed necklace reconstruction with one repeated gap value

Let a binary necklace have total length n, and cyclic positive marker-to-marker gaps. Suppose at least three gap values occur exactly once and at most one value occurs more than once. Then the multiset of directed cyclic windows of length k=floor(2n/3) determines the necklace up to rotation, among all binary necklaces of length n. No restriction on the number of occurrences of the repeated gap is needed.

## What the deck reads

Marginalize the k-window deck to any length at most k. For a consecutive list of gaps with sum at most k-1, the marginal counts the binary pattern starting at a marker, ending at a marker, and having the specified intervening gaps. Hence we know the multiplicity of every such visible gap list. The deck also gives the total marker count by looking at the first position of each window.

If any window sees every marker, it gives the cyclic gap word, including the final gap recovered from n. Otherwise every gap is at most n-k (a gap of length at least n-k+1 would leave a complementary marker-spanning arc of length at most k-1). Thus all individual gaps are visible. Any necklace with the same deck falls in exactly the same case and has the same gap multiset. If all gaps are distinct, apply the argument below using zero-length intervening runs, or simply read visible adjacent pairs and fill at most two missing arrows uniquely. For three or four distinct gaps, the separate three/four-marker results are not needed here: the theorem as stated also includes three distinct gaps, which are handled in the paragraph on small compressed order below.

## Compress the one repeated gap

Write lambda for the repeated value, and a_1,...,a_s for the singleton gap labels in cyclic order (s>=3). Between successive singleton labels a and b there is a run of r copies of lambda, possibly r=0. Its compressed seam has span a+r lambda+b. A seam is visible if its span is at most k-1, in which case its two endpoint labels, direction and exact run length can be read. Total span over compressed seams is n+S, where S is the sum of the singleton gaps. At most two compressed seams can be hidden:

* If s>=4, three hidden seams plus one other seam would cost at least 3k+3>2n: the endpoints of every seam are distinct positive integers.
* If s=3, three hidden seams would require 3k<=2n-R lambda, where R is the number of repeated gaps. Since 2n-3k<=2 and R>=2, this forces equality, lambda=1, R=2, and all three seam spans equal k. In this equality case the run opposite each singleton is determined by that singleton by the same affine formula, so the three runs have distinct nonnegative lengths. Three distinct such lengths sum to at least 3, contradicting R=2.

Thus all but at most two directed arrows of a simple cycle on the singleton labels are known. Their completion to a single directed cycle is unique: with two missing arrows the only other bijection between free tails and heads would split the proposed cycle into two cycles. This also works for three singleton labels. In the all-distinct case the same span argument applies for s>=4. For s=3, three hidden seams would require each to consume k plus a total excess at most 2; their three spans are distinct, so the excess is at least 0+1+2=3. This settles the remaining all-distinct case.

## Recover both run lengths, even when both bridges are hidden

For a missing seam a -> b put m=min(a,b) and C=floor((k-1-m)/lambda). The partial gap blocks anchored at the shorter endpoint read the run length exactly if r<C; otherwise they prove r>=C. This uses forward blocks at a or backward blocks ending at b, as appropriate. C is nonnegative since all singleton gaps are visible. If at most one run is unresolved, the total R resolves it.

Suppose two runs remain unresolved and there were two distinct distributions with the same R. With caps C_1,C_2, any such ambiguity requires R>=C_1+C_2+1 (the visible runs only increase R). Since lambda C_i+m_i>=k-lambda, this gives
\[
n=R\lambda+S\ \ge\ 2k-\lambda+S-m_1-m_2.
\]
The two compressed edges are distinct even as undirected edges, since s>=3. One can choose distinct endpoints, one for each edge, avoiding the largest singleton gap (each has another endpoint, and two distinct edges cannot both be confined to the same allowed singleton). The sum of the two minima is no larger than the sum of those chosen endpoints. Therefore S-m_1-m_2 is at least the largest singleton, which is at least 3. Using lambda<=n-k now gives n>=3k-n+3>n, a contradiction.

The long-window deck only needs to retain the order of the singleton labels and one-sided read lengths at the missing seams. Two incomparable repeated gap values are the next genuine obstruction to this compression; a single repeated value cannot hide a different reconstruction once three singleton anchors remain.
