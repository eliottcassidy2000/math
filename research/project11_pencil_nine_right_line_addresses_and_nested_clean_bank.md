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
