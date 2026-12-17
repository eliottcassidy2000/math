# The error distance of the jointly minimal reflected Pascal walls

Use [Hardy's uncompressed rigidity](https://github.com/eliottcassidy2000/math/commit/4307db396f4a6d6fd19cbe4bbb0e490305b17f31) for masks attaining both the smallest degree-j truth support and the balanced report budget. Their active width is n=j+1. For n≥5, the exact distance between distinct full boundary-disagreement traces among these configurations is
```
n=2k:     D = 2^(k+1)−4;
n=2k+1:   D = 2^(k+1)−2.
```
The result allows different active address sets in a larger ambient dyadic strip. It is a classification of robust recovery within the jointly minimal binary family, not of arbitrary masks or prime rows.

## All pair distances

A codeword is specified by the active set U and an unordered balanced bipartition A,B of U, corresponding to a pattern and its complement. Its ANF report support is
```
{ S ⊊ U : A⊆S or B⊆S },
```
which has F(n)=2^|A|+2^|B|−2 elements. If two codewords use the same U, pass to omitted supports: the common reports are the nonempty subsets of the four intersection cells of their two bipartitions. If the cell sizes are c_ij, the distance is exactly 2(F(n)+4−Σ 2^c_ij).

For even n orient the two partitions so their intersection cells have sizes k−a,a,a,k−a, with 1≤a≤floor(k/2); distinct codewords mean a≥1. The sum of exponentials is strictly maximized at a=1. This gives common count 2^k and distance D. For n≥6, there are k² nearest neighbors (one exchange across the cut). For odd n the small side is intrinsic. With a elements of it replaced, the four cell sizes are k−a,a,a,k+1−a, 1≤a≤k. The common count is 3·2^(k−a)+2^(a+1)−4. Convexity shows the maximum is at an endpoint; a=k wins strictly for k≥2. So the nearest neighbor has disjoint minority sides, leaving one common majority bit; its common count is 2^(k+1)−1. There are k+1 such neighbors.

If active sets differ, let I=U∩U'. Each partition has at most one whole side inside I. If either has none, the two report supports are disjoint. Otherwise denote the available sides by A,C; the common count is 2^(|I|−|A∪C|). It is at most 2^(ceil(n/2)−1), because |I|≤n−1 and |A∪C|≥floor(n/2). Equality is realizable: keep exactly the same smaller side and replace one variable in the other side. This gives strict separation from the nearest distances at fixed active U, so dropping the assumption of known U does not worsen the full-trace bound.

## What the top report layers alone can certify

When U is known, keeping only the degree-(n−2) reports records one bit per pair: 1 exactly when the *omitted* pair lies on the same side. The Hamming distance between two pair records is h(n−h) where h is the Hamming distance between any oriented shore labelings. This follows because pair equality flips exactly across the set of changed bits. Up to swapping the labels of one partition, the smallest nonzero h is 2 in even width, and 1 in odd width, so the exact degree-(n−2) subbank distances are 2(n−2) and n−1 respectively. They retain the same nearest geometries as the full report bank, but only a linear amount of its protection. The degree-(n−1) layer on its own determines the active set (its support consists of all n subsets obtained by dropping one active bit) but never distinguishes the balanced partitions. When two different active sets are allowed the distance of that top layer is at least 2(n−1), sharp for active sets differing in one variable.

Hence in the full-trace binary model arbitrary e erasures and t substitutions are uniquely correctable precisely when e+2t<D. This is the ordinary minimum-distance criterion on this restricted codebook. No claim is made for mixtures containing nonextremal traces or for a prime-guided choice of the correct model.

### Replay and older sources

The direct ANF-support census checked 97,580 pairs at (m,n)=(7,7),(8,7),(8,8),(9,8),(9,9). In particular odd n=7 gives 14 at the same active set vs 28 when active sets differ, and even n=8 gives 28 vs 44.

[Petersen prime-wheel erasure](https://github.com/eliottcassidy2000/math/commit/55098e4d84b397594d4ab3c3ce09b45acc288249), [Mondrian terminal corners](https://github.com/eliottcassidy2000/math/commit/34a3aad6fbf1ec71944bb9c3065145de3a6af151) and [Fibonacci phases of Berggren trees](https://github.com/eliottcassidy2000/math/commit/f852add9de253bbf71d9aa6cd2a534207f30b2e2) suggest, respectively, pricing complete observations, distinguishing equal budgets from equal marked patterns, and keeping the active chart separate from its phase. These are independent archives, not ingredients in the proof.
