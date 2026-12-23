# All mixed cubic-mask metagraphs recursively fold K2,3 blocks at powers of six
23 Dec 2026. Completes the topology not handled by the [functional 2/3 cycle transfer](https://github.com/eliottcassidy2000/math/commit/f6001b35c48ca9428126a74f9f9bf220cf77934d). In particular 6|m need not force exponential enumeration. Applies to arbitrary local tensors on this arithmetic graph, not just one specific count.

Let G_m have vertices Z/m and one named directed edge 3k→2k for each k modulo m (retain loops). Each edge is a register of dimension d, initial d=2 for raw cubic chirality masks. A vertex has one tensor on its incident registers. The count is the tensor contraction, with initial local leaf sums absorbed as in the previous theorem.

**Sixfold gluing theorem.** If m=6n, group the named edges by k mod n. Each block consists of exactly six edges, between two source vertices {3k,3k+m/2} and three target vertices {2k,2k+m/3,2k+2m/3}, hence a directed K2,3 before possible identification of a physical vertex between the two shores. Every source vertex belongs to exactly one source block, every target vertex to exactly one target block. A vertex is shared by source and target iff divisible by6. Write shared vertex 6h, h modulo n. Its source block is 2h mod n, and its target block is 3h mod n. Assign its entire local tensor to its source block, and fuse the two registers arriving from its target block into a single new register of dimension d². This connector goes from block 3h to block 2h. Target-only and source-only tensors stay in their own block. The new block graph is exactly G_n, with local tensors obtained by summing all six internal edge registers, and with register dimension d². If a shared vertex is on both shores of the same block, retain the resulting new self-loop; this is just a local trace, not an omitted constraint.

Proof of equivalence: every original edge belongs to one block, and every original tensor is assigned to exactly one block. At each shared vertex the original incoming pair is passed jointly, with both indices retained, to the block holding the tensor. This is a bijection of summation assignments before and after regrouping, including loops. The contracted value is unchanged. The six-edge K2,3 arises because k→k+tn (t=0..5) simultaneously sweeps t mod2 on the source shore and t mod3 on the target shore. Thus the mixed 2/3 chart is the exact five-slot shore operation on *two versus three* physical slots (K2,3 itself is planar, distinct from K3,3); its next gluing graph has the same form.

**Complexity.** Let t=min(v2(m),v3(m)). Iterate until m/6^t has one functional orientation (2 or3 invertible). Register dimensions are d_j=2^(2^j). At a block there are at most five external ports, each dimension d_j², and six internal variables dimension d_j, so at most d_j^16 assignments suffice to construct the next tensor. Finish with tree peeling and cycle matrices on the functional graph, using bounded degree tensor contraction. A conservative arithmetic bound for the complete process is O(m 2^(16*2^t)), i.e. fixed-depth linear arithmetic and worst-case 2^O(m^log_6 2) times a polynomial. This is subexponential in m even when 6^t=m, unlike scanning 2^(3m) patterns. No claim of optimal bond compression: actual tensors can have smaller rank. In particular initial shared vertex is an 8×4 map, and just fusing the 4-state incoming pair is enough regardless of its rank.

## Initial tensor and independent exact census
For the raw cubic count set each local factor to 32 rho(k,e), sum over local leaf mask bits. For k=0 it is32; for k=1 it is32 if e=0,28 if e=1; k=2 gives30 or24. The overall conversion from contraction to raw cube count multiplies by 2^R/32^m=2^(-2m). No approximation is present. To independently check the formula we built all local tensors from these integer tables and eliminated named edge bits using minimal current union scope, multiplying factors before summing each bit. Exact outcomes:
```
m   R    distinct cubic moments
6   18   63191384064
9   27   15865840985702400
12  36   3919540948427184537600
18  54   243084711824158281711273300197376
24  72   15077611631849418899725060748885486469120000
36  108  58000279192429481568782741231869058518489938194223939452928000000
```
All divisions exact; independent m6 and m9 agree with earlier peer computations. Additional checks at m48,54,72,108,144 completed by width <=10 in this direct elimination (empirical width, not universal bound). The theorem supplies a deterministic bound even when the heuristic elimination width grows.

Archive roots:
* [Cubic character Schur kernel tiling](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-character-schur-kernel-tiles.md): whole equation transported across a synchronized CRT coset. Here each six-edge equation tile is an actual K2,3 block and the named two-edge overlap must move together.
* [Affine deletion compound rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-deletion-kernel-and-compound-rank.md): a joint retained register is needed when separate projections miss the same difference. Here the two-edge port is fused as one index without any loss, so no independence assumption.
* [Marked weighted Ferrers Collatz carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-weighted-ferrers-carry-descent-certificate.md): physically distinguish source labels and parity rails; this metagraph's 2/3 quotient is an actual carried block relation, not a Collatz termination proof.
This resolves the finite raw-cubic census recursively on all depths, not general tournament enumeration or an absolute shtuka.
