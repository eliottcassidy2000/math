# Nine right lines suffice, with an explicit clean pencil sub-bank

**PROVED for the supplied ternary pencil chart.** Use the same 96 named graph–graph meetings and 192 free scalar digits as the [one-shore lower bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/74628154ed6c8e740f4cd3c56b2ff08f75b03b21/sources/fermat-project11-ternary-pencil-one-shore-sums-only-327.md). Every read is the sum of two scalar digits from different meetings on a shared named graph, and can be corrupted or erased as a whole. The [independent 27-link construction](https://github.com/eliottcassidy2000/math/commit/ec026bc4c8c50d683a0e8b1c03b01daaab26c995) uses one cycle of left groups. Here the exact number of **distinct named right lines** is **nine**, with the same minimum **27 right reads**, and an invertible **192-read clean sub-bank** retains every one of those right queries. All 27 right reads are retained verbatim in the clean sub-bank. No change of local scalar bases or of the incidence lift is used.

## Lower bounds apply to all admissible banks

A singleton digit must appear in at least three sums for one wrong reply. Thus 288 is the minimum, and at equality every digit has degree three. A left group cannot have zero exterior incidences: its wholly internal cubic bank would have only 9 or 12 sums, ruled out by the one-shore result (even with repetition). Each left group has an even number of exterior incidences by summing degree three over its even number of digits. It therefore needs at least two. The exterior total is at least 27 right reads.

Moreover the distinct named right lines used by such reads have to meet all 27 left lines in the residue meeting graph. The [published 96 labeled meetings](https://github.com/eliottcassidy2000/math/blob/c62aefe1cf06436fdd9cc0b477368d29bbc80d7d/research/project11_ternary_pencil_same_named_graph_sparse_optimal_prism.md#exact-cycles) supply 27 neighborhood bit masks. None of their 2,220,075 eight-subsets covers all left lines (enumerate increasing right labels and OR the masks). A smaller covering set would extend to an eight-set, so nine is necessary. This is a lower bound even if one allows different right addresses at the two ports of a single group. 

## Labeled cover and local port construction

Choose the following partition of left groups, indexed by the indicated right line:
* right 0: left 12, 14, 18
* right 1: left 2, 3, 7
* right 4: left 15, 17, 24, 0
* right 5: left 6, 13, 16, 22
* right 8: left 4, 5, 9
* right 9: left 8, 10, 21
* right 14: left 19, 25
* right 19: left 1, 11
* right 25: left 20, 23, 26

On each left group order its meetings with the assigned right line first. Its two digits are ports numbered 0 and 1, and the other meeting pairs are (2,3), (4,5), and (6,7) if applicable. Use one of three **internal** graphs (edge ij means the ternary sum of digits i and j):
```
group       keep in one-error bank                    delete for clean sub-bank
six         02 04 13 15 24 25 34 35                          04 13 25
eight-even  02 03 14 16 24 25 36 37 47 56 57                 03 16 24 57
eight-odd   02 03 14 16 24 27 35 36 47 56 57                 03 16 24 57
```
Each partition group has at least one eight-digit line; choose its first such line as eight-odd, and use eight-even on the others. In each right group cyclically connect digit 0 of a left group to digit 1 of its successor. Each such read uses the same right line and distinct meetings. A two-member group produces two distinct read supports, not repeated sums. Every digit now has degree three.

For each internal graph every nonzero ternary vector gives at least two nonzero internal sums, and every nonzero vector vanishing at both ports gives at least three. This is a finite check of at most 3^8−1 vectors for a template; the same replay verifies no internal edge uses two digits of one meeting. If a global input has two nonzero left groups it already gives at least four internal nonzero reports. If it has only one, either its internal sums give three or a nonzero port gives a further exterior sum, since the adjacent other group vanishes. Hence the 288-read bank has distance three without needing global connectivity.

The deletion lists are internal perfect matchings. Removing them preserves all exterior reads and leaves, inside each left group, a path through both ports. Its vertex count is six or eight in the even templates; in the odd template it is five, with one separate internal triangle. Stitch the paths around each right group. Since exactly one path in each has odd size, each stitched cycle is odd. The resulting 192 reads form nine internal triangles and nine stitched odd cycles. A ternary sum bank on an odd cycle is invertible: in its kernel the digits alternate, and returning around an odd number of edges forces a digit to equal its own negative. Hence the sub-bank is clean and injective. It is **not** a one-erasure bank. Invertibility of the 192×192 matrix implies that some input produces a syndrome supported on any prescribed one report. This means retaining all right reads with an optimal one-erasure sub-bank remains a separate task.

[Standalone verification of cover, distance-three port templates, and clean nested cycles](https://github.com/eliottcassidy2000/math/blob/b7112a77557f40670d93752857e9031d04378669/04-computation/project11_pencil_nested_right_shore_bank_20261215.cjs). These are finite marked observer results, not arithmetic gluing or an identification of the Lean source pivot.

## Globally optimal erasure nesting needs eleven distinct right addresses

[Lagrange](https://github.com/eliottcassidy2000/math/commit/c4e4ccb8f541ac135a6e301fbba91d69ca590f73), [Euler](https://github.com/eliottcassidy2000/math/commit/e6f9d0b127c50b89a28798ae38b71803f073a7a6) and [Nemenyi](https://github.com/eliottcassidy2000/absolute-shtuka/commit/446119edd5e7d473edf7cb3a07eb67dbf6fd8c29) independently settle existence of globally optimal nesting with the same 27 right links. Imposing the address constraint gives a different optimum: **a nested 192-clean/193-one-erasure/288-one-error bank keeping 27 identical right links needs precisely eleven distinct named right lines**, not nine.

For the lower bound, a distance-two bank with only 193 reads on 192 free digits must be connected on the digits. Each nonempty connected component on n digits needs at least n+1 reads by the dimension bound after erasing one of its own reports. Thus contracting left groups in the 288-read super-bank also gives a connected graph. At 27 right reads we already know each left group has exactly two exterior incidences. The contracted graph must therefore be a Hamilton cycle on the 27 distinct left names. Project ten chosen right lines to a graph on left names by making the neighbors of each right line a clique. It necessarily contains that Hamilton cycle if the nested bank exists. Of the ten-subsets of right labels, 5,187 cover all left names. Exhaustive Hamilton search over these graphs finds none: fix the starting name, extend a simple path, and prune when an unused vertex has fewer than two neighbors among the unused names and the two current ends. The search has no time cutoff, and revisiting a failed state with the same current end and unused set cannot change it. Fewer than ten would also produce a cycle in some ten-subset.

An eleven-name witness uses right lines 0, 1, 2, 3, 5, 6, 12, 17, 19, 20, 21. Its left order and successive right labels are:
```
2 3 4 0 25 24 19 16 6 22 13 10 21 14 12 26 18 11 1 9 20 5 17 8 15 23 7
1 6 3 3 3 2 2 5 5 5 12 12 12 0 0 0 19 19 20 20 21 21 17 17 17 6 1
```
At equal incoming/outgoing right label, use the two ports on that meeting as above; otherwise use one digit of each of the two meetings. For both port types and both block sizes, the replay provides internal distance-three-off-the-ports gadgets and a Hamilton path from the first port to the second. In left group 10 replace that path in the erasure sub-bank by two disjoint triangles, one per port. Exactly as in the earlier independent constructions, the 193-edge graph is now two odd cycles joined by a path. Deleting any single edge leaves an odd cycle in every component: a bridge creates two odd components, and a cycle edge leaves the other cycle. This is equivalent to trivial kernel for the ternary sum readout. Remove one triangle edge to get the injective clean sub-bank, without touching any right query. The local two-report argument still proves distance three for the full super-bank. [Complete labeled construction and exhaustive ten-address check](https://github.com/eliottcassidy2000/math/blob/5a4ab7b602bcd0991da97bd11262ac2f960b000a/04-computation/project11_pencil_eleven_right_line_connected_nested_bank_20261215.cjs).

For clarity: nine and eleven price **different** constraints. Nine attains the optimal one-error bank with minimal right-query count, and also contains a clean sub-bank. Eleven is forced only when an optimal 193-read erasure sub-bank must be present at that same minimum 27 right-query count. Neither count asserts a common arithmetic lift across the two pencil charts.
