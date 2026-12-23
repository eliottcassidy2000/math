# Complete six-axis alternating analytic/partition rank census in characteristic two

**FINITE-EXACT orbit census; analytic partition-rank proof on each chart.** Read [crypto-notes 211, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000211-partition-rank-vs-analytic-rank/README.md). [Hadamard's exact gated wedge](hadamard-wedge-trilinear-partition-analytic-rank-exact-20261223.md) solves the gated model. We extend to EVERY alternating trilinear form on F2^6, retaining full contraction ranks. The orbit representatives were previously found in the rank-six seven-probe project; we independently replay their complete census and add the exact analytic/partition ranks. No general rank theorem is claimed.

Represent an alternating form by its 20 coefficients on increasing triples of 0..5, and write e_ijk for the corresponding exterior basis. Let h_j count a∈F2^6 for which T(a,−,−) has rank j. Its bias is E_a 2^(−rank)=Σ_j h_j 2^(−j)/64. Analytic rank is negative binary logarithm of bias; partition rank for trilinear tensors is slice rank.

| representative | orbit size | (h0,h2,h4) | bias | partition rank |
|---|---:|---|---|---:|
| 0 | 1 | (64,0,0) | 1 | 0 |
| e012 | 1395 | (8,56,0) | 11/32 | 3 |
| e014+e023 | 54684 | (2,30,32) | 23/128 | 3 |
| e015+e024+e123 | 468720 | (1,7,56) | 25/256 | 6 |
| e045+e123 | 357120 | (1,14,49) | 121/1024 | 6 |
| e024+e025+e035+e125+e134 | 166656 | (1,0,63) | 79/1024 | 6 |

The orbit sizes sum to 1,048,576. In particular in this six-axis model the three radical-free types ALL have exact partition rank six, but three distinct analytic ranks. Every contraction-rank histogram uniquely identifies its orbit. The numbers 11,23,25 and 79 appear here as actual rational probabilities, not numerical identifications with other topics.

## Analytic proof of the partition ranks

A slice-rank≤r decomposition gives subspaces U,V,W of the three arguments, with total codimension≤r, on whose product T vanishes (intersect kernels of each slot's linear factors). Conversely such vanishing gives a slice decomposition of size at most that codimension by extending bases of U,V,W and allocating tensor entries to first outside slot. In particular the ordinary dimension-six upper bound is six.

The first nonzero chart restricts to the three-dimensional volume form; three slices suffice and two are impossible since any subspaces of total codim≤2 on that three-space admit independent representatives. For the second chart the same lower bound applies, and it is a common-gate alternating wedge, with three-slice upper bound.

Consider a radical-free chart, suppose sum of codimensions≤5, and let U have largest codimension c. If c≤1, then any nonzero u gives a rank≥2 map, but actually one may choose a rank-four contraction in U: dimension(U)≥5 exceeds the size of the low-rank set (at most 15 including zero). Restricting V removes at most one rank, leaving ≥3, but image annihilation by W demands rank≤1. Contradiction.

If c≥2, any u∈U with rank-four contraction is impossible, since restricting V removes at most codim V rank, and adding codim W requires c+codim V+codim W≥c+4≥6. Thus U lies in the union of the rank-zero and rank-two directions. The last chart has only rank-four nonzero contractions, so impossible (U nonzero since c≤5).

For e015+e024+e123 the rank-two directions together with zero are precisely L=span(e3,e4,e5) (direct inspection of contraction blocks, or the explicit 64-direction table). If c≥4 then codim V+codim W≤1, which cannot kill even one rank-two contraction. Thus c=3 and U=L. Project V,W onto A=span(e0,e1,e2); their image dimensions are at least 3−codim V and 3−codim W, summing to ≥4 and individually positive. Choose independent projections, so their wedge is nonzero. T(L,V,W) is the full perfect matching of L to Λ² A, so some u∈L has nonzero value. Contradiction.

For e045+e123 the rank-two set with zero is the union of the two disjoint volume 3-spaces A,B. A subspace of their union must lie in one (adding nonzero elements from both otherwise leaves the union). Again c≥4 is impossible by rank two, so U equals one volume space. Project V,W to that space and choose independent projections, then find u completing a basis. The other volume term vanishes on U. Contradiction. This proves slice rank six in all remaining charts.

## Reproducible exact orbit algorithm

Enumerate masks s=0..2^20−1 in lexicographic triple order. For each unvisited mask, BFS under all 30 elementary transvections x_i→x_i+x_j, i≠j, acting on exterior monomials. Each transvection toggles the coefficient of the triple obtained by replacing i by j in every source triple containing i but not j. Over F2 these generate GL6 (row swaps are products of three transvections, ordinary Gaussian elimination needs no nonidentity row scaling). Thus each BFS gives exactly one orbit, no orbit skipped; smallest mask representatives returned 0,1,20,1064,1536,12640. Exhaustive coverage totals above.

For each representative, contract all 64 vectors and binary-eliminate its 6×6 alternating matrix. Independently certify partition ranks by enumerating all 2825 RREF subspaces of F2^6. For each pair U,V, form span{T(u,v,−):u,v basis vectors}. Minimize (6−dim U)+(6−dim V)+rank(span). The annihilator of the span supplies optimal W. Prune when partial rank/codimension already reaches best; the three radical-free charts each used 2,589,529 eligible pair checks, returning min six. The first two returned three. This is redundant against the analytic lower proof, but tests the whole subspace budget.

## Archive and peer

* [Rank-six cyclic five charts](cauchy-tower-rank-six-cyclic-five-charts-and-asymmetric-search.md): same orbit chart census independently recovered; partition rank six does not by itself resolve the seven-probe null-partner problem.
* [Five skew pair probes](euler-rank-six-five-skew-exterior-probes.md): named probes distinguish the entire 20-bit form, while the complete contraction-rank histogram classifies its GL6 orbit only.
* [Gauss rank-six no twisted legs](gauss-rank-six-seven-probe-no-twisted-legs-or-swaps.md): alternating slices and symmetry obstructions are distinct from the cyclic tensor's rank-five required slices; our even ranks cannot be substituted for those actual matrices.
* [Hadamard's gated wedge rank](hadamard-wedge-trilinear-partition-analytic-rank-exact-20261223.md): our first two nonzero types are exactly its rank-two and rank-four gates. Radical-free transition gives actual 3→6 partition rank while analytic rank remains much lower; this is a finite tensor analogue for the user's triple/tetrahedral discussion, not a theorem about Moore graphs.

No general partition-versus-analytic-rank bound, ordinary automorphism tower classification, or absolute shtuka construction.