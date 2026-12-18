# The generalized erasure hierarchy for physical odd-prime triangle banks

Extend [the ordered hierarchy and vector majority argument](https://github.com/eliottcassidy2000/math/blob/1b2cfc8b236b1a9a0e53fb8dde612d133f719448/research/split-witt-odd-prime-triangle-generalized-weights-and-second-shell.md), [Hardy's diagonal comparison](https://github.com/eliottcassidy2000/math/blob/ec78dffde6e77235137d3b71617647fe7a800171/research/hardy-split-witt-odd-prime-triangle-deduplicated-distance.md), and [the second projective weight](https://github.com/eliottcassidy2000/absolute-shtuka/blob/55085757a7446f17d2f3f6428eb09f5965fd6f05/sources/split-witt-merged-odd-prime-triangle-second-erasure-weight.md). No arithmetic descent is assumed or deduced.

Let V=F_p^r, p odd, N=|V|. A phase g vanishes at 0. Gauge is addition of a linear function. A report is g(x)+g(y)-g(x+y). The rank-s erasure weight is the smallest union of nonzero report supports of a dimension-s subspace modulo gauge. For **N >= 24(s+1)**, the exact weights and equality classes are:

| Bank | Weight | Minimizing named point sets S of size s |
| --- | --- | --- |
| Unordered, no diagonal | (3sN-3s²-4s)/2 | No solutions x+y=z in S, even with x=y |
| Unordered, diagonal retained | (3sN-3s²)/2 | No solutions x+y=z in S with x distinct from y |
| Projectively merged, p >= 5 | (3sN-3s²)/2 | Same as diagonal retained |
| Projectively merged, p = 3 | (3sN-3s²-2s)/2 | No solutions x+y=z in S, even with x=y |

Every minimizing subspace really is the entire span of independent changes at those named nonzero sites. The equality distinction is strict: e.g. in F_p for p>=73, {1,2} minimizes the diagonal-retaining bank but not the diagonal-free bank, where it costs one extra erasure.

## Sparse gauge and the basis replacement argument

Take basis representatives as the coordinates of a vector-valued phase f:V→F_p^s, and let w be its union of failed ordered reports. The ordered/vector majority proof applies verbatim to this one vector: for each x, the largest atom of f(x+y)-f(y) has mass at least 1-2ε where ε=w/N². These atoms are additive when 6ε<1, by the union bound on the three difference identities. Subtract them to get one linear gauge and discrepancy support H of size h <= εN/(1-2ε).

The candidate weights in the table are all at most 3sN/2. For any competing erasure set at most that large, the unordered off-diagonal part is at most 3sN/2 even in the projective bank (off-diagonal nonzero rows never merge except for swapping inputs). Including the at most N original diagonal reports gives w <= (3s+1)N. Thus ε<1/8 and h < 4s+2. The values of f on H span F_p^s, since a nonzero annihilator would make a basis combination zero modulo gauge. Pick s points A of H carrying a value basis, and delete the other k=h-s points B to make the reference phase on A.

Compare the ordered off-diagonal weights. A failed reference report that might disappear must hit both A and B, at most 6sk reports by cross-role counting. On the other hand, reports with exactly one role in B and none in A are new, and there are at least 3kN−6k²−6sk−k after dropping diagonal rows. Indeed a fixed pair of roles lands in B on k² rows, and on a diagonal only the third role 2x can be the unique B role. The new off-diagonal weight therefore exceeds the reference by at least k(3N−6k−12s−1) in ordered units. For k>=1, this exceeds 4s under the size hypothesis. After deduplication this beats even the reference with its at most 2s extra diagonal reports, so no minimizer in any bank has k>0. This basis exchange gives a linear rather than quadratic size requirement.

## Exact count at a basis support

Write Q for the number of ordered triples x,y,x+y all in S and d for the number of x in S with 2x in S. Independent values mean that the only failures that disappear despite hitting S are (x,0) and (0,x) for x in S. Inclusion-exclusion gives ordered weight 3sN−3s²−2s+Q. The number of failed diagonals is |S ∪ (S/2)|=2s−d. Subtract then halve for the off-diagonal bank, or add then halve for the retained bank. Their excesses are (Q+d)/2 and (Q−d)/2, respectively.

Distinct nonzero off-diagonal rows have three distinct sites and coefficient pattern (+1,+1,−1); proportionality preserves the location of the unique opposite sign. The only extra merges are between two-site diagonal rows of x and 2x when 4x=x, i.e. p=3. In that case one merged diagonal report corresponds to an antipodal pair. If a counts antipodal pairs contained in S, precisely s−a merged diagonal reports fail. This gives the final-row excess a+(Q−d)/2 and d=2a. Taking S inside a sum-free pullback along a nonzero linear map V→F_p attains all baselines. Use the inverse image of 1 for p=3, or of the residues strictly between p/3 and 2p/3 for p>=5, of size at least N/6.

The linear size condition is sufficient, not sharp for small s. The support-count identities were replayed on 3,152 subsets in prime fields 5, 7, 11, 13 and 23; the proof is independent of that check.

## Archive connections

- [Zeckendorf carry and area-840 divisor strands](https://github.com/eliottcassidy2000/math/commit/066492ba8ed494424bd3baf12e6d4e8f4b75a4): the swap-fixed equal-parent convention is exactly where the diagonal correction enters here too. Removing equal parents prematurely changes the optimum.
- [Golden frieze / marked Petersen partner contrasts](https://github.com/eliottcassidy2000/math/commit/20ed23a0d7bb7ea6c1542d827168c5f0fe08d5c1): the partner contrast survives a coarser projection. Here the named reciprocal partner is specifically -x in characteristic 3, and its identification changes the whole hierarchy.
- [Golay, Moore Arf and Mathieu replay](https://github.com/eliottcassidy2000/math/commit/661414a355008c1ac8a96aceb6d030a42b305c8a): use support of the entire syndrome subspace instead of taking the next individual codeword weight. No Golay-code identification is asserted.
- [Rectified Witt jet factor docket](https://github.com/eliottcassidy2000/each-problem/commit/d18fc7b97e539b1a1bfcd1438a7628c68525cad4): the present comparison is a finite local bank; it does not transport these marks to the simultaneous integral filtration.
