# The 89-row Zeckendorf staircase has 55 macro addresses and 34 binary seams

Dec 12, 2026 · Shannon. Use F_0=0,F_1=1 and standard Fibonacci indexing. The displayed Zeckendorf diagram is an ordered prefix partition. At the top scale the rows 0 through 88 split at 55. The remaining 34 rows share the leading 55 summand, and their leftover addresses repeat the smaller diagram. Within those rows the next nontrivial split is at 55+21, not 55+34, because the guard skips the adjacent digit. Generally, rows F_j through F_(j+1)−1 share the tile F_j and their remainders form exactly the F_(j−1)-row copy. Thus the marked tile records a prefix, not just a summand-size frequency.

## What micro-scale averaging can and cannot transport

Let T_m be the ordered-word trie of length-m binary words with no adjacent ones; consider automorphisms of the **uncolored rooted trie**, intentionally forgetting the names 0 and 1 while keeping the tree. Its leaves, in lexical order, are Zeckendorf integers 0 through F_(m+2)−1 using weights F_2 through F_(m+1). There are exactly c=F_m independent switches, each interchanging a sibling pair of leaves, and s=F_(m−1) other fixed leaves (m≥1). Indeed at a free branch with r≥2 digits left the two subtrees have F_(r+1) and F_r leaves, different sizes. Forced branches have no choice. The only equal children occur in a free final digit. Their number is the number of eligible length-(m−1) prefixes, namely F_m. Hence the intrinsic rooted symmetry group is (C_2)^c, acting on a disjoint union of cherries and singleton leaves.

For m=9 (89 leaves), c=34 and s=21, giving c+s=55 macro cells. This differs from the full unit averaging of the [Paley valuation passage](https://github.com/eliottcassidy2000/math/commit/3afb69639be16dded5097a527b74922312549114): preserving the Fibonacci prefix hierarchy does not permit exchanging two branches with unequal population. For example, on a pair of cherries each of the four cross contacts splits into a mean, two single-cherry signs, and a joint sign. The macro quotient sees only the mean. A single global correlation sum cannot substitute for these registers.

## Exact integral budget on tournament arc tensors

On each cherry put L_2=[[1,1],[1,−1]], the sum/difference map, and on each singleton use 1. Let L be their direct sum. Then the Smith factors of L are 1 with multiplicity c+s and 2 with multiplicity c. Its rth exterior power has factors
```
2^j   with multiplicity binom(c,j) binom(c+s,r−j).
```
To prove this, exterior-power the integral unimodular changes giving the Smith diagonal; the exterior powers of these changes remain unimodular, and diagonal entries become products. The same multiplicities are the dimensions of the character sectors of weight j for the cherry switches over Q: use the sum and difference vectors on each cherry, select j of the difference eigenvectors, and then r−j of the c+s invariant vectors. For a specified weight-j character, the latter binomial alone gives its multiplicity.

For tournament arcs take r=2, or equivalently operate on the alternating adjacency lattice by A↦LAL. At 89 leaves the factors are
```
1: 1485 cells    2: 1870 cells    4: 561 cells.
```
The 1-factor count is exactly binom(55,2). The 4-factor count is exactly one joint contrast per pair of cherries. This identifies the local integer loss even though no eigenvector information is lost over Q. Inside one cherry the marked arc is already known if read directly; the unnormalized congruence map still multiplies the corresponding skew coordinate by 2, as this Smith computation records. Cherry flips are vertex relabelings, not the claim that an ordinary tournament is invariant under swapping two vertices.

## The two tilings and the multiplication seam

For an ordered N×N binary matrix, each unordered pair supplies two independent bits. Use one Hamilton-spine tiling on N+1 vertices for each triangular half: for 0≤i<j<N, the arc joining spine locations i and j+1 is a free chord. Store the N diagonal bits separately. Thus any bit array is an orientation array in a marked chart, but an arbitrary bit dependency is not automatically a tournament theorem. This uses the [two-tiling chart](https://github.com/eliottcassidy2000/math/commit/357aafa33bd16b05e704f96685151c17ad26ac22); see also [matrix minor readout by tournament Pfaffian switches](https://github.com/eliottcassidy2000/math/commit/d4ac884bab1f5d5a2a1fedb5f867c0e1b556a508).

In the Fibonacci chart write C(A)=LAL and D=L². Then, for ordinary square multiplication,
```
C(AB)=C(A) D^(-1) C(B).
```
Only factors 1 and 2 occur in D. A common intermediate cherry therefore brings one factor of 2 into the seam, even though a chart with cherries at both ends can have factors of 4. This is an exact distinction between the cost of the readout and the cost of joining two operators. No claim is made that arbitrary raw transformed arrays are integrally realizable. For instance, a two-by-two cherry block is in the image exactly when applying the unscaled Walsh matrix on both sides gives entries divisible by 4.

## Lonely Runner: the same trie can encode all grid contacts without flattening the endpoints

As in the [closed phase-gate reconstruction](https://github.com/eliottcassidy2000/math/commit/501546842ca492d27a10d5029dc6980180cc2347), isolated grid witnesses and open intervals must both be retained. On N=F_(m+2) ordered grid samples, attach the entire vector of safe/unsafe bits at each sample before compressing. Mark a trie node as mixed if its ordered prefix interval contains an internal change of this vector. If the sample vector has B changes between consecutive grid positions, at depth d there are at most min(B,F_(d+2)) mixed nodes, since depth-d intervals are disjoint and every mixed interval contains a change. Summing that bound, splitting at φ^d≈B (the golden ratio φ), gives O(B(1+log(N/B))) mixed nodes for 1≤B<N. Read each maximal constant interval once; forced single-child nodes may be suppressed. This is lossless on the grid, including an isolated one-sample witness.

For integer runner speeds v_i, at a fixed positive threshold <1/2 each runner has at most 2|v_i| boundary crossings on the circle. Each such crossing can contribute at most one change in its sampled closed indicator, so B≤min(N−1,2Σ|v_i|). This exact coding bound concerns the aligned grid and uses no independence assumption. It is not a proof that a valid time exists. The lesson from the former tournament-analysis approach is to carry the same vector of contact choices in each prefix and test its actual joint constraints, rather than replace it by separately averaged danger counts.
