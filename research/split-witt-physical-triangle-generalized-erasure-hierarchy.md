# The generalized erasure hierarchy for physical odd-prime triangle banks

Extend [the ordered hierarchy and vector majority argument](https://github.com/eliottcassidy2000/math/blob/1b2cfc8b236b1a9a0e53fb8dde612d133f719448/research/split-witt-odd-prime-triangle-generalized-weights-and-second-shell.md), [Hardy's diagonal comparison](https://github.com/eliottcassidy2000/math/blob/ec78dffde6e77235137d3b71617647fe7a800171/research/hardy-split-witt-odd-prime-triangle-deduplicated-distance.md), and [the second projective weight](https://github.com/eliottcassidy2000/absolute-shtuka/blob/55085757a7446f17d2f3f6428eb09f5965fd6f05/sources/split-witt-merged-odd-prime-triangle-second-erasure-weight.md). No arithmetic descent is assumed or deduced.

Let V=F_p^r, p odd, N=|V|. A phase g vanishes at 0. Gauge is addition of a linear function. A report is g(x)+g(y)-g(x+y). The rank-s erasure weight is the smallest union of nonzero report supports of a dimension-s subspace modulo gauge. For **N >= 24(s+1)**, the exact weights and equality classes are:

| Bank | Weight | Minimizing named point sets S of size s |
| --- | --- | --- |
| Ordered | 3sN-3s²-2s | No solutions x+y=z in S, even with x=y |
| Genuine (three distinct nonzero sites, unordered) | (3sN-3s²-6s)/2 | Sum-free, and no antipodal pair |
| Unordered, no diagonal | (3sN-3s²-4s)/2 | No solutions x+y=z in S, even with x=y |
| Unordered, diagonal retained | (3sN-3s²)/2 | No solutions x+y=z in S with x distinct from y |
| Projectively merged, p >= 5 | (3sN-3s²)/2 | Same as diagonal retained |
| Projectively merged, p = 3 | (3sN-3s²-4s)/2 | No solutions x+y=z in S, even with x=y |

Every minimizing subspace really is the entire span of independent changes at those named nonzero sites. The equality distinction is strict: e.g. in F_p for p>=73, {1,2} minimizes the diagonal-retaining bank but not the diagonal-free bank, where it costs one extra erasure.

## Sparse gauge and the basis replacement argument

Take basis representatives as the coordinates of a vector-valued phase f:V→F_p^s, and let w be its union of failed ordered reports. The ordered/vector majority proof applies verbatim to this one vector: for each x, the largest atom of f(x+y)-f(y) has mass at least 1-2ε where ε=w/N². These atoms are additive when 6ε<1, by the union bound on the three difference identities. Subtract them to get one linear gauge and discrepancy support H of size h <= εN/(1-2ε).

For all unordered and projective banks their proposed optima are at most 3sN/2. The genuinely three-site unordered part is at most this large, since no two genuine reports are proportional except by swapping inputs. Add back at most N ordered diagonals and N ordered antipodal reports to bound w <= (3s+2)N. This bound also holds in the ordered bank, whose proposed optimum is less than 3sN. Thus ε<1/8 and h < 4s+3. The values of f on H span F_p^s, since a nonzero annihilator would make a basis combination zero modulo gauge. Pick s points A of H carrying a value basis, and delete the other k=h-s points B to make the reference phase on A.

Compare the ordered genuine three-site weights. A failed reference report that might disappear must hit both A and B, at most 6sk reports by cross-role counting. On the other hand, reports with exactly one role in B and none in A are new, and there are at least 3kN−6k²−6sk−k after dropping diagonal rows. Indeed a fixed pair of roles lands in B on k² rows, and on a diagonal only the third role 2x can be the unique B role. Remove at most another 2k new rows of type (b,-b) or (-b,b), with b in B. Rows with zero input always report zero. The new genuine weight therefore exceeds the reference by at least k(3N−6k−12s−3) in ordered units. For k>=1 this exceeds 8s under the size hypothesis. The reference has at most 2s ordered diagonals and 2s ordered antipodal rows. Even after deduplication, the gain in genuine rows alone beats all non-genuine reports of the reference in any of the banks. Consequently every minimizer has k=0. This basis exchange gives a linear rather than quadratic size requirement.

## Exact count at a basis support

Write Q for the number of ordered triples x,y,x+y all in S and d for the number of x in S with 2x in S. Independent values mean that the only failures that disappear despite hitting S are (x,0) and (0,x) for x in S. Inclusion-exclusion gives ordered weight 3sN−3s²−2s+Q. The number of failed diagonals is |S ∪ (S/2)|=2s−d. Subtract then halve for the off-diagonal bank, or add then halve for the retained bank. Their excesses are (Q+d)/2 and (Q−d)/2, respectively.

Distinct nonzero off-diagonal rows have three distinct sites and coefficient pattern (+1,+1,−1); proportionality preserves the location of the unique opposite sign. An antipodal pair has a two-site row with coefficients (+1,+1); a diagonal row has coefficients (2,−1). The only extra projective merges occur at p=3: the two diagonals at x and −x are also proportional to the antipodal row (x,−x). If a counts antipodal pairs contained in S, the off-diagonal bank has s−a antipodal rows in its failure union. Removing them gives the genuine excess a+(Q+d)/2. In the ternary projective bank keep just one report per occupied antipodal pair, rather than the two diagonals and one antipodal report. This gives the final-row excess a+Q/2, since d=2a. These corrections agree with [Littlewood’s independent support count](https://github.com/eliottcassidy2000/absolute-shtuka/commit/1fd2b5260ed1751a201deaf1061a59302842d17e), whose quadratic size requirement is replaced here by the linear basis comparison. To attain all baselines take a sum-free, antipode-free set. Pull back 1 for p=3; for p>=5 pull back the residues strictly between p/3 and 2p/3 after keeping just one of each antipodal pair. The resulting size is at least N/12, more than enough.

At N=243 and s=8, the ordered, genuine, off-diagonal, diagonal-retaining and ternary projectively merged weights are 5,624, 2,796, 2,804, 2,820 and 2,804 respectively. The last two banks with equal counts in this example have different minimizing supports in general (over p>=5); over p=3 they admit the same minimizers but not the same physical rows.

The linear size condition is sufficient, not sharp for small s. The support-count identities were replayed on 3,152 subsets in prime fields 5, 7, 11, 13 and 23; the proof is independent of that check.

## Archive connections

- [Zeckendorf carry and area-840 divisor strands](https://github.com/eliottcassidy2000/math/commit/066492ba8ed494424bd3baf12e6d4e8f4b75a4): the swap-fixed equal-parent convention is exactly where the diagonal correction enters here too. Removing equal parents prematurely changes the optimum.
- [Golden frieze / marked Petersen partner contrasts](https://github.com/eliottcassidy2000/math/commit/20ed23a0d7bb7ea6c1542d827168c5f0fe08d5c1): the partner contrast survives a coarser projection. Here the named reciprocal partner is specifically -x in characteristic 3, and its identification changes the whole hierarchy.
- [Golay, Moore Arf and Mathieu replay](https://github.com/eliottcassidy2000/math/commit/661414a355008c1ac8a96aceb6d030a42b305c8a): use support of the entire syndrome subspace instead of taking the next individual codeword weight. No Golay-code identification is asserted.
- [Rectified Witt jet factor docket](https://github.com/eliottcassidy2000/each-problem/commit/d18fc7b97e539b1a1bfcd1438a7628c68525cad4): the present comparison is a finite local bank; it does not transport these marks to the simultaneous integral filtration.
