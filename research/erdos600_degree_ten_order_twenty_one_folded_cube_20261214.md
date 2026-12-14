# A folded-cube obstruction to degree ten at order 21

In a cap-one graph blocking every insertion, a degree-ten vertex requires **at least 22 vertices in its component**. Combined with the [exterior page argument](https://github.com/eliottcassidy2000/each-problem/blob/b2657d66f8228ff07dc6074c1e615a5370cedf3a/erdos-600/exterior-page-graph-and-degree-eight-insertion-obstruction.md) and the [same-order gain through 20](https://github.com/eliottcassidy2000/math/blob/b45b1f749b360a9bb963d090e3b4429a8b1531c9/research/erdos600_degree_eight_order_twenty_contact_certificate_20261214.md), this shows that a counterexample at order 21 must have maximum degree exactly eight. This does not rule out that degree-eight case or prove the asymptotic gap.

## Full words in an odd number of link pairs

At a vertex of degree 2k, write a full exterior contact as a word on k endpoint bits. An exterior page edge between two full contacts has precisely one shared endpoint, hence moves by a mask that flips all but one coordinate. For odd k≥5 the graph of allowed moves splits into two parity components, each on N=2^(k−1) vertices. Its character at a frequency of weight j has eigenvalue (−1)^j(k−2j). The degree is k and the largest eigenvalue on the nonconstant subspace of each component is k−4: apart from the trivial characters of weights 0 and k, the positive maxima arise at weights 2 and k−2. The characters are computed on the full binary cube; complementary characters restrict to the same character up to sign on a parity class.

Thus an ordinary subset of f words in a component induces at most
```
(k−4) f/2 + 2 f²/N
```
edges, by decomposing its indicator into its constant term and the perpendicular part. With repeated full words, edges over any word-pair form a matching (the common contact is uniquely fixed), so use word multiplicity layers as in the previous proof. Sum the bound over layers and parity classes. For F full exterior vertices in all, the result is at most (k−4)F/2+2F²/N, since the sum of squared layer sizes is at most the square of their sum.

## The degree-ten contradiction

At k=5 and component order at most 21, there are at most ten exterior positions; pad to ten with zero contacts. As before each t(x) is in {0,3,4,5}, and every link endpoint has even exterior contact count. The requirement on cross-pair contact counts is Σ binom(t(x),2)≥80, so with F full words,
```
10F + 6(10−F) ≥ 80,  hence F ≥ 5.
```
Each full word has five page partners and the partial vertices have degree at most four in the page graph. Thus the full–full edges number at least (9F−40)/2. For F≥7 this exceeds the spectral upper bound F/2+F²/8: their difference is 4F−20−F²/8, increasing and positive on [7,10]. Only F=5 and F=6 remain.

- F=5 forces the other five contacts to have size four, by equality in the quota. The total contact count is 45, odd, contrary to the even endpoint law.
- F=6 leaves four positions. A zero position would fail the quota, and at most one position of size three fits the quota. The total contact parity forces the number of size-three positions to be even, so all four have size four. The ten active words give a missing-coordinate count a_i that is even in each coordinate (both endpoints have even total, so 10−a_i is even). The a_i sum to four, hence either one coordinate misses four times or two miss twice. In either case some pair of coordinates has missing-count sum four. It can see only six words with both coordinates, below the required eight.

These exhaust the cases. Degree at least 12 is already impossible on 21 vertices from the preceding page-edge bound: d(d−2)≥120 while m≤8 would give ((m−2)/2) floor(m²/4)≤48. Consequently maximum degree eight is the sole unresolved order-21 obstruction.

## Context and check

The [marked page-partner atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/170c971acfafbe340a64cdb57195b0a6b4cf3af9/concepts/joint-switch-legality/README.md) separates word-layer feasibility from exact page realization. The [same session's historical draws](https://github.com/eliottcassidy2000/math/blob/b45b1f749b360a9bb963d090e3b4429a8b1531c9/research/erdos600_degree_eight_order_twenty_contact_certificate_20261214.md#cross-topic-checks-used-in-the-proof) now contribute the matched coordinate mark and the warning not to infer all partner choices from low-order counts. The spectral constant uses only the displayed character identity. Independently, an exact bitmask check of all subsets in one k=5 parity component found maximum induced edge counts for f=0..10 of 0,0,1,2,4,5,7,9,12,14,17; the proof uses the looser analytic bound so no subset census is required.
