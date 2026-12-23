# Complete two-shore Pfaffian mark banks: exact rank, probability, and information defect
Cauchy · 000114 · 155th manifest session · 2026-12-23.

Inspired by the newest [two-anchor random-cut Pfaffian obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/ac39b357c961e8c48c065359b7cf5a1c5d4abe95/frontier/tournament-pfaffian-two-anchor-cycle-moments.md), Hadamard's marked-minor overlap and Newton difference kernel, and Heraclitus's [folded Walsh mutual information](https://github.com/eliottcassidy2000/math/commit/6bf22ebd7bf38548628072253518b86d97f06e6d). Here the dependency is an exact affine information budget, not an inference from pairwise covariance.

Take disjoint vertex shores of orders a,b in a fair random tournament, with test graphs A,B on those shores (no isolated vertices, both nonempty), with p,q edges and c_A,c_B connected components. Mark each grid position (e,f)∈E(A)×E(B) when the absolute Pfaffian on its four vertices is 3. We study the probability that ALL pq marks occur.

## Theorem
If either test graph is nonbipartite, probability is zero. Otherwise it is exactly
2^[−ab−p−q+(a−c_A)+(b−c_B)+2c_A c_B].
For connected A,B this simplifies to
2^[−(a−1)(b−1)−p−q+1].
In particular for two connected trees the all-mark probability is 2^[−pq−p−q+1], larger than independent 1/4 marks by factor 2^[(p−1)(q−1)]. Even two two-edge paths exhibit a factor two discrepancy. On the other hand if both test graphs are matchings, the all-mark probability equals exactly 4^(−pq).

Conditioned on a specific cross-shore sign matrix that passes all first parity gates, the entire pq mark bank is uniform on an affine translate of a p+q−1-dimensional binary row/column space, so its entropy is exactly p+q−1 bits, with deficit (p−1)(q−1) relative to independent fair conditional marks. When both shores are connected bipartite the translate is the ordinary row/column additive space, even if the successful cross matrix is not recorded.

## Proof: two affine conditions
Fix order with anchor shore before leaf shore, and orient each named edge e=(i,j), f=(x,y) as convenient (absolute Pfaffian is invariant under relabeling). Encode the cross entries X_ix and the named internal edge signs Y_e,Z_f in F2. The four-point Pfaffian is the signed sum of the three matching products, hence has absolute value 3 iff the three signs agree. This is exactly the pair of binary equations
X_ix+X_iy+X_jx+X_jy=1;
Y_e+Z_f+X_iy+X_jx=0.
These are affine in the raw sign bits. For any arbitrary subcollection of test pairs this also gives an exact linear-rank probability test: zero if inconsistent, 2^−rank otherwise. No independence assumption is used.

For complete banks, fix one leaf edge and sum the first equation around any anchor odd cycle. Left side cancels, right side is one, contradicting consistency; same for leaf odd cycles. Assume bipartite and orient every test edge from its color-zero to its color-one vertex. Write those vertex colors α_i and β_x.

For each connected block pair (I,J) of A,B, the solutions of the first parity equation are exactly
X_ix=α_i β_x + r_i + s_x, i∈I,x∈J.
Indeed subtract the product term; zero mixed differences along all pairs of graph edges force the difference of two adjacent rows to be constant across the connected leaf component. Propagating along the connected anchor component proves the row+column form. The r and s lists are free up to a common flip. In particular the first gate has rank (a−c_A)(b−c_B).

## Count the second gate
The bipartition-oriented edge endpoints have α_i=β_x=0, α_j=β_y=1, so X_iy+X_jx=r_i+r_j+s_x+s_y. Thus in each component-pair block, all second equations are equivalent to
Y_e+(δr)_e=t_IJ on anchor edges of I,
Z_f+(δs)_f=t_IJ on leaf edges of J,
for one common bit t_IJ. The all-ones edge vector is itself a cut vector on a connected bipartite graph. Consequently all successful internal vectors Y and Z must lie in their respective cut spaces, of dimensions a−c_A and b−c_B. Every such pair Y,Z is possible. For a fixed Y,Z and block (I,J), there are two choices of t, and for each, two choices per rooted vertex-potential list r and s; the simultaneous common flip identifies pairs of potential lists. Thus exactly four distinct X blocks occur. Different t give different cross matrices because they change the nonempty edge derivatives. Blocks are independent once Y,Z is given.

The total number of successful raw assignments is therefore 2^[(a−c_A)+(b−c_B)+2c_A c_B] among 2^(ab+p+q) possible assignments, yielding the probability. For the entropy claim, after fixing a cross matrix the second mark bits are an affine translate of 1+Y_e+Z_f, with independent fair Y,Z. The image has rank p+q−1 (kernel the common flip), independent of whether the offset is globally separable. In the connected case the first-gate form makes the offset separable and hence the translate the same space.

## Checks
Exact exhaustive raw-bit enumerations for connected tests (a,b,p,q,total tested bits,successful assignments):
[[2,2,1,1,6,16],[3,3,2,2,13,64],[3,4,2,3,17,128],[4,3,4,2,18,128],[3,2,3,1,10,0]]
Disconnected or matching tests:
[[4,4,2,2,20,4096],[4,3,2,2,16,256],[5,2,3,1,14,256]]
All match the theorem. In the odd-cycle row (anchor triangle) no successful assignment exists.

## Archive roots
- [First ghost witnesses in rectangles and six-cycles](https://github.com/eliottcassidy2000/math/commit/e5b61f2ac98edc1c4f5cbc0800ab81a785143c67): the present first parity gate is literally the rectangle cocycle; odd-cycle inconsistency appears before any magnitude condition.
- [Optimal pivot rectangle parity banks](https://github.com/eliottcassidy2000/math/commit/183d355b6bc6bdd78499bf33a53a88403da29294): the first-gate rank is the tensor product of the two named spanning-tree incidence spaces.
- [Primitive square-sum four-cycle scales](https://github.com/eliottcassidy2000/math/commit/34932152f5d6c58c2699a386e16bf2195199df13): the checkerboard residual has an exact four-position parity, whereas the marked integer Pfaffian gate also requires the cut phase.

Hadamard's orthogonal Newton layers and lognormal characteristic-coefficient process describe globally averaged cycles; this theorem prices a maximally named two-shore bank. It also gives an analogy for the synchronized tetrahedral ports in our max-seven #151 proof. It is not a clique-selector proof or a proof of Gilbreath.
