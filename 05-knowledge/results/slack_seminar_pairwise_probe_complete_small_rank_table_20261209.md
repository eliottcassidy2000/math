# Complete small-rank two-sparse probe budgets over finite fields

This supplements the [gain-graph distance criterion](slack_seminar_two_sparse_gain_probe_distance_20261209.md), [ternary small-rank formulas](https://app.slack.com/archives/C0CR5PHT4LR/p1796860265902439), and [rank-at-least-five construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796860236864659). A probe is a linear row with at most two nonzero coefficients on r hidden field coordinates; repeated rows are allowed. Require minimum Hamming distance D.

**New exact cases.** Rank two over any field of size q costs \(\lceil(q+1)D/q\rceil\). Rank three over \(\mathbb F_4\) costs 3 at D=1, costs \(\lceil3D/2\rceil\) for odd \(D\ge3\), and costs \(3k+1_{3\nmid k}\) at \(D=2k\). Rank three over q≥5 and rank four over q≥4 always attain \(\max(r+D-1,\lceil rD/2\rceil)\), except for the previously known rank-four \(\mathbb F_4\) case at D=3 (seven rows). With the binary and ternary formulas, this completes all ranks and distances.

## Rank two

Every projective row is allowed, and each nonzero input kills exactly one of the q+1 row directions. Distributing the multiplicities as evenly as possible gives maximum distance \(n-\lceil n/(q+1)\rceil=\lfloor qn/(q+1)\rfloor\), proving the formula.

## Rank three over the four-element field

For even D=2k, at n=3k the incidence bound forces all rows to be binary and each vertex degree to be exactly 2k. Thus each pair bundle has size k. On full support the zero count is \(A(x)+B(y)+C(xy)\) for two ratios in the order-three unit group (possibly invert one ratio), with each multiplicity function of total k. Its average is k. Distance 2k forces the count to equal k for every pair of ratios; averaging over one ratio at a time forces all three multiplicity functions to be constant. Hence \(3\mid k\). This obstruction recurs at arbitrarily large distances.

A reusable distance-six block has each of the three unit gains once per pair, nine probes. Full support satisfies exactly three and every proper support crosses six. The D2 and D4 blocks cost four and seven: use respectively an unbalanced triangle plus one unary, or two distinct gains per pair plus one unary. Stack with the D6 block to meet the even formula. At D3 use the [five-row construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796860216524739). At D5 use distinct gains with bundle sizes (2,3,3), eight rows. All cuts meet five, and full support satisfies at most one per bundle. At D7 put a unary at vertex 1, all three unit gains on each pair touching it, and four probes on the opposite pair split (2,1,1) among gains. There are eleven rows, of which at most four vanish on full support. The only cut of size below seven separates vertex 1, with six crossings. The unary detects when vertex 1 is supported, and otherwise the four internal opposite comparisons detect at least two. Stack the D3,D5,D7 bases with the D6 block.

## Rank three over q≥5

A distance-four block has two different gains per pair, six rows. Choose the sets so the product of the first two is disjoint from the third. For q=5 take the order-two subgroup twice and its other coset for the third; for q>5 take \(\{1,g\}\) twice and choose two gains off \(\{1,g,g^2\}\), for a generator g of the unit group. Then full support kills at most two rows, and every proper support crosses four. The D3,D5,D6 bases from above use enough distinct gains also in these fields, and stacking the D4 block handles the remaining distances (D1 unary, D2 unbalanced cycle plus unary).

## Rank four over q≥4

Distance four uses a doubled four-cycle with distinct gains in each bundle; distance six uses doubled \(K_4\). Distance seven uses \(K_4\) with opposite-edge pair multiplicities 2,2,3, all distinct gains per bundle. Each singleton cut has size 7, each two-two cut has size at least 8, and full support satisfies at most six of fourteen. At distance five use a doubled four-cycle plus both diagonals, ten rows. Both diagonal gains are 1. A proper support with only four crossings on the doubled cycle crosses at least one diagonal. Full support could fail only by satisfying both diagonals and one gain per doubled edge. The diagonals force the four cycle ratios to be \(x,x^{-1},x,x^{-1}\). For q≥5 use disjoint gain pairs on the first and third bundles. For q=4 use \(\{1,g\}\) and \(\{1,g^2\}\) there, so x=1 is the only common choice, then use \(\{g,g^2\}\) on the second bundle to eliminate it. These are exact-size blocks at D4,D5,D6,D7; stack D4 thereafter. The previously proved D3 threshold uses the sphere bound and \(K_4\) plus a unary for q=4, and six readings for q≥5. D1 and D2 are as above.

The rank-three four-element exception is a period-six effect in D. It comes from requiring a balanced distribution of gains within each pair at the incidence optimum, not from a shortage of candidate pairs.
