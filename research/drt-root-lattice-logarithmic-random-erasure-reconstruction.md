# Logarithmically many randomly erased DRT marks: the second shell still reconstructs

Follow-up to the [exact two-erasure theorem](https://github.com/eliottcassidy2000/math/commit/94a2bbe848957f98687edb0bd881f7749fabb0e4).

Let M be any signed n-site doubly regular tournament, M²=J−nI. Its marked n-primary relation lattice is K=M Z^n. Erase a uniform r-subset D of labels, keeping a root among the others, and observe K_D=K intersect the coordinate-zero constraints on D. For every fixed ε>0, if 2≤r≤(1/3−ε)log₂n, then with probability 1−O(4^r/n), **the first nonzero shell of K_D alone determines M up to global converse and any permutation of the r erased labels**. The bound is uniform in the DRT. This is about identifiable finite marked data, not the running time of a lattice solver.

## Deterministic balanced-signature criterion
Write S for the retained labels. Partition S into 2^r classes by the signs in each row against D. Assume each size is at least n/2^(r+1), and n>4^r(r+2^(r−1)−1)/2. These inequalities are sufficient.

The shortest full-lattice vectors ±Me_j have exactly one zero and cannot survive. The next shell consists of ±M(e_a+e_b), of squared norm 2(n−2); its odd positions name a,b. A pair survives precisely when the signatures of a,b are opposite. Thus the pair graph is the disjoint union of c=2^(r−1) complete bipartite graphs, all nonempty. For distinct pairs P,Q their canonical shell vectors have scalar product n|P∩Q|−4, which is never zero for n≥7.

If N has the same observed shell, parity support identifies every pair, and the nonzero scalar products synchronize all signs up to global converse. After that sign correction E=M−N kills all pair sums and the all-ones vector. The pair sums span a space of dimension |S|−c (one bipartite constraint per component). The all-ones vector is independent of it. Consequently rank E≤r+c−1, and operator norm ≤2sqrt(n) because M,N have operator norm sqrt(n). The number of flipped arcs is ||E||_F²/8≤n(r+c−1)/2.

Within each opposite-signature component, the columns of E alternate sign, so skew symmetry forces every internal coordinate to vanish. If an entry between two components is nonzero, every arc between them flips. Each component has size ≥n/2^r. Such a rectangle costs ≥n²/4^r flips, exceeding the rank budget by the assumed inequality. Thus the entire retained principal submatrix B is the same.

Write, in retained/erased order, M=[B C;−Cᵀ F] and N=[B C';−C'ᵀ F']. Their square identities imply CCᵀ=C'C'ᵀ. Since C contains all 2^r sign vectors as rows it has full column rank. Hence C'=CQ for an orthogonal r×r matrix Q. Every row of C' is again a cube vertex, so Q maps the whole sign cube bijectively to itself. Its induced symmetry is a signed permutation (it permutes the edges, whose vectors are exactly ±2e_i). From the retained row sums C1=C'1 and full rank, Q1=1; therefore it is an ordinary permutation. Comparing off-diagonal blocks of M²=N², BC+CF=J and BCQ+CQF'=J, gives C(FQ−QF')=0 because JQ=J. Hence F'=QᵀFQ, exactly the erased-label permutation. All these permutations and global converse really preserve the embedded observed shell, since the erased vector coordinates are zero; full cube signatures imply none of the permutations fixes M. There are exactly 2r! distinct labelled boards.

## Uniform random erasure estimate
For any s≥1 and s labels a_1,...,a_s define the signed correlation
 R(a_1,...,a_s)=Σ_x ∏_j M_(x,a_j).
With labels iid uniform, the square expectation has an exact formula by the DRT Gram identity:
 E R²=Σ_(x,y) [(MMᵀ)_(x,y)/n]^s
     = n(1−1/n)^s+n(n−1)(−1/n)^s.
For s≥2 this is ≤n+1, and for s=1 it is zero. Sampling s labels without replacement instead is conditioning on distinctness. For r=O(log n), that event has probability ≥1/2 for large n, so E R²≤2(n+1) for every s≤r.

For the uniform r-tuple D, let T=sum over nonempty subsets I of D of |R(I)|. By Cauchy–Schwarz E T²≤2(n+1)4^r, so Pr(T>n/4)≤32(n+1)4^r/n². The count of any prescribed sign signature σ among retained vertices is the expansion
  2^(−r) Σ_(x∉D) ∏_(a∈D)(1+σ_a M_(x,a)).
Deleting the r omitted sites from each correlation costs at most r. Hence this count is ≥2^(−r)(n−r−T−r(2^r−1))≥n/2^(r+1) on T≤n/4 whenever r2^r≤n/4. Both this inequality and the deterministic rank inequality hold for large n when r≤(1/3−ε)log₂n. The result follows. In particular for each fixed r, all but O_r(1/n) of the r-mark deletions are good, *irrespective of which DRT* was chosen.

## Scope and bridge
The threshold 1/3 is a sufficient rank-versus-complete-rectangle budget, not proved optimal. Exceptional erased sets may have empty signature classes or highly unbalanced opposite classes. The theorem does not require Paley arithmetic or existence of DRTs of all orders. It upgrades the archived [Fano/signature simplex](https://github.com/eliottcassidy2000/math/blob/18cdc2583777d4153e4bc4c30273d6707f131b3e/01-canon/theorems/THM-4911-the-signature-simplex-of-a-tournament-equicentric-equilateral-skew-hadamard-and-the-fano-line-code.md) into a random-erasure reconstruction theorem; [marked integral lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/drt-root-dual-lattice-two-mark-erasure.md) explains why intrinsic metric alone cannot recover the labels. Compare [relative primary gluing](https://github.com/eliottcassidy2000/each-problem/commit/3dd68478ea181504aa5928615cd2db201ec06fe2): the surviving choices are a single global sign and real missing-label permutations, not independently chosen local signs. A parallel Collatz question is whether a common affine residue lattice could give a rank budget for competing prefixes; no descent claim follows from this comparison.
