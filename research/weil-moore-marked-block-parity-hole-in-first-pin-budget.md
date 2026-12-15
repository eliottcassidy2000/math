# A fractional hole after marking a largest Moore overlap block

Near the first surviving imposed budget for a hypothetical degree-57 Moore guard, there is a concrete repeat-block profile that passes even the *fully named fractional pair equations*, but cannot split into the individual mover partitions. This answers the local packing question, not the graph existence question. Compare the [overlap-gap argument](https://github.com/eliottcassidy2000/math/blob/058e737851d1fb5519b5a13a41dbf2e57c3c6108/research/weil-moore-57-pin-lower-bound-51-overlap.md) and the [marked Ferrers packing calculation](https://github.com/eliottcassidy2000/math/blob/0b8874a72b8ebfcccb9907263542bc3ddacea88b/research/determinant-cover-fixed-word-packing-saturation.md).

Use 51 moved labels, and mark a largest overlap block L of size 6. There are 45 outside labels. An overlap block is the set of moved vertices adjacent to one deleted vertex. Every pair of moved labels belongs to exactly one overlap block. No other block meets L in more than one point.

Specify this profile in addition to L:
```
      meeting L in one point:  67 blocks of size 5, 1 block of size 3
      disjoint from L:         39 blocks of size 6, 2 blocks of size 2
```
The cross-pair count is 67·4+1·2=270=6·45, and the outside-pair count is 67·6+1+39·15+2=990=binom(45,2). Total duplicate charge is 5+67·4+2+39·5+2=472; the profile corresponds to 3250−58·51+472=764 survivors. Thus the displayed survivor and largest-overlap coordinates sit in the current necessary ranges; this does not assert passage of every graph/spectral test.

In the fractional pair design, put weight one on L. For each of the other four types, spread its prescribed count uniformly over all labeled subsets of that type. Every inside pair is then covered once by L; symmetry and the two pair counts imply every cross pair and every outside pair has weight exactly one. This is a feasible rational solution even when all 1275 pair addresses are kept, not just their sums.

In an integral packing, fix any marked mover v∈L. The blocks through v other than L must partition all 45 outside labels, because each pair (v,w) has one block. But each permitted block through v contributes either 4 or 2 outside labels. Their sum cannot be 45. In fact every marked mover needs at least one meeting block of even total size; distinct marked movers require distinct such blocks. This gives a cheap parity facet on the integer profile, not present in the fractional pair-capacity polytope.

The same hole exists with **52** movers and a marked block of size 7, leaving 45 outside labels: take 78 meeting blocks of size 5 and one of size 4, plus 24 disjoint blocks of size 7 and one of size 6. The cross charge is 78·4+3=315 and the outside-pair count is 78·6+3+24·21+15=990; use the same uniform fractional assignment. Only one meeting block contributes an odd number of outside labels, whereas the seven marked movers require at least seven distinct odd contributions. This example is only about the pair equations, not stronger graph-specific constraints.

This differs from the fixed-word positive Ferrers problem: fractional feasibility with its XOR checks there is integral in the quoted carrier; here the named cuts themselves each have a parity requirement. Keeping addresses matters even after exact pair conservation. No conclusion about an actual degree-57 graph, the sextic, or actual-prime runs follows from the fractional profile.
