# Eight-site endpoint tariff and the six zero-interior types

Extend the [five-site local tariff](https://github.com/eliottcassidy2000/each-problem/commit/84d6d1a027fb01e069d1040fc58b2b389763e6dc). Let H and B count permutations having zero and one backward consecutive arc respectively. For all m≥9, **B≥(8/3)H**; for all m≥17, **B≥(16/3)H**. The same argument gives B≥(93/37)H when m≥8 and B≥(186/37)H when m≥15; use the larger applicable bound. For a reversed wrap the closing fraction is at most (m+2)/(m+2+B/H). Separately, all 320 exceptional labelled five-site two-boundary configurations with positive legal stock and zero one-defect stock fall into exactly six marked types below.

## Endpoint certificate

The exact minima of b/h among one-endpoint masks X of each size, restricted to h>0. Entries are left unreduced in the observed form:

    n=6: 18/15 33/15 51/20 61/27 69/32 93/37
    n=7: 93/37 190/59 216/64 225/72 246/87 315/120 504/189
    n=8: 504/189 825/225 819/198 1044/261 1191/318 1338/375 1485/432 1899/477

Here h=Σ_(i∈X)g_i and b=Σ_(i∈X)z_i+Σ_(i∉X)g_i, with g_i and z_i internal legal and one-defect permutations ending at i. The eight-site minimum is attained with a single allowed end (one representative has score-sorted canonical code 600626 and the selected representative's end mask 1). The unrestricted endpoint mask at order 8 gives the stronger 211/53 at that order only. Bounds at larger orders follow by conditioning on each literal legal suffix after the first eight sites: its first vertex sets the only end mask. Sum the inequality over all suffixes; the defects counted lie among the first eight edges. Apply converse/reversal for the last eight. These banks are edge-disjoint for m≥17; their sum does not presume independence. The seven-site argument is identical with seven edges. For m=7 or m=8 with an empty suffix, use their unrestricted rows.

## Exact replay specification

Starting with one singleton representative, append a vertex with every incident orientation to each previous representative. Keep one per canonical code: enumerate vertex permutations of the enlarged board in nondecreasing order of outdegree, and choose the smallest big-endian triangular adjacency bit string in the order (0,1),(0,2),(1,2),(0,3),… (increasing second coordinate, then increasing first). This produces 12, 56, 456, 6880 representatives for n=5,6,7,8. It is complete by deleting the last vertex and transporting via an isomorphism. Every mask on each representative is checked, so a different choice of representatives does not affect any minimum. The finite DP is:
```
G[{i},i]=1; Z[{i},i]=0
for each larger S and i in S:
  G[S,i]=sum(G[S-i,j] for j in S-i if j→i)
  Z[S,i]=sum(Z[S-i,j] for j in S-i if j→i)
         +sum(G[S-i,j] for j in S-i if i→j)
for each mask X:
  compare b/h by integer cross multiplication, for h>0
```
Positive endpoint mask counts by size (on one representative per isomorphism class) are
```
6: 262 713 998 780 324 56
7: 2787 8700 14822 15116 9240 3136 456
8: 51313 182849 369172 465576 375692 189448 54584 6880
```

## Interior zero catalogue

With start mask X, end mask Y, for each word with k internal backwards arcs give it total defect k+[first∉X]+[last∉Y]. Enumerate all 1024 five-site boards, 120 words, and pairs of nonempty masks. Sum the legal and one-defect stocks using the first/last matrices indexed by k=0,1. Keep only positive legal stock and zero one-defect stock. Canonicalize each marked board simultaneously over the 120 relabelings by minimizing the integer A+1024X+32768Y; here A is **little-endian lexicographic** in the usual pair order (0,1),(0,2),(0,3),(0,4),(1,2),… and A's bit is 1 iff the smaller label points to the larger one. The complete list is (A,X,Y,orbit size,legal word count):
```
(368,2,1,40,3)  (271,1,3,40,3)  (368,3,1,40,3)
(271,3,3,40,3)  (283,2,1,120,1) (369,2,1,40,3).
```
In particular every zero has at least one boundary mask of size ≤2, and both masks in fact have size ≤2. Local zeros do not demonstrate that arbitrary concatenations of them exist, or give a linear-in-m tariff.

Archive connections: [perfect closure classification](https://github.com/eliottcassidy2000/each-problem/commit/0fbb550e9d0fb2ae9e8ef048129d7dbc9da9fbbc) records the exact boundary-cut identity before taking ratios; [ordered-cover Walsh multipliers](https://github.com/eliottcassidy2000/each-problem/commit/41cb40e3a445c317e6931ccb33a0af07ad9ee0bb) average over slots, while the local zero types require both named ends; [physical common-suffix capacity](https://github.com/eliottcassidy2000/abstract-structures/commit/66ca7fe95320d67ebb465c76a911e12f00292d2c) distinguishes a fixed actual suffix from an independently designed one. The fresh quantitative bounds are for every deterministic core, not just the random-core ratio or unrestricted Hamilton extremality.
