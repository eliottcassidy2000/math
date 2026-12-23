# Boolean-span rigidity behind a single modular distance histogram

Cycle 45/223. [Source 201](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000201-delsarte-lp-limit) contrasts fake distance histograms with simultaneous inner products of actual codewords. The following elementary exact result concerns the extreme all-zero residue case, not the source's drifting ripples or the asymptotic code-rate problem.

## Theorem
Let p be an odd prime and C any nonempty set of binary length-n words whose mutual Hamming distances are divisible by p. Translate one codeword to zero by coordinatewise XOR; regard the resulting words in F_p^n, and let their span have dimension d. Then:
1. The span V is totally isotropic for the usual dot product, and |C|≤2^d, d≤floor(n/2).
2. If |C|>(3/4)2^d, V∩{0,1}^n consists of disjoint-block constant words: coordinates in each nonempty block share one bit, all other coordinates zero. There are d such blocks, each of size divisible by p. In particular n≥pd. C is contained in the complete block cube, although C need not equal it.
3. In **every systematic coordinate frame** (choose d independent coordinate projections), the remaining n−d linear coordinate forms contain at least
`max(0,ceil((pd−n)/(p−2)))`
forms that are neither zero nor a single basis bit. Thus if n<pd there is a physical named obstruction in every projection frame, even though the distance residue itself is only one scalar.
The 3/4 cutoff in (2) is sharp in general.

## Proof
Since p is odd and C was translated to include zero, each weight is 0 mod p, and d_H(x,y)=wt(x)+wt(y)−2 x·y. Hence x·y=0 for every translated pair, and the full span is isotropic by bilinearity. Nondegeneracy gives d≤n/2. A set of d independent coordinate projections identifies V linearly with F_p^d. Every Boolean vector in V is then determined by a binary pivot word, so |C|≤2^d.

Every remaining coordinate form is linear in the pivot bits. A form involving at least two nonzero coefficients fails to be Boolean on at least one quarter of pivot words: condition on all but two such bits. For a translate a of their four values a,a+b,a+c,a+b+c, with b,c≠0, the four cannot all lie in {0,1}; if a is Boolean, then forcing a+b,a+c Boolean forces b=c=1−2a, making a+b+c non-Boolean for odd p. A single non-unit nonzero coefficient fails on half. Therefore if >3/4 of the entire pivot cube is realized by translated C, every coordinate is zero or a basis bit. The whole pivot cube then lifts, forming the stated blocks. The squared norm of the ith basis vector is its block size mod p, forcing that size divisible by p. This proves (2).

For (3), write the systematic generator [I_d | B], with m bad coordinate columns of B, where bad means neither zero nor a standard unit vector. Let c_i count the standard unit columns equal to e_i. If R collects just the bad columns, isotropy gives RR^T=−diag(1+c_i). Thus m≥rank(RR^T)=#{i:1+c_i≠0 mod p}. Each i not counted on the right needs c_i≥p−1, and Σ c_i≤n−d−m. We obtain
`m ≥ d−(n−d−m)/(p−1)`,
which rearranges to the asserted ceiling. This applies to every systematic frame and does not assume the bad columns have independent supports.

For sharpness at the boundary 3/4, take two pivot bits x,y and form V by repeating x on p coordinates, y on p coordinates, and x+y on p coordinates. Their pairwise dot products are zero modulo p, the span dimension is 2, and exactly (0,0),(1,0),(0,1) lift to Boolean words. These three span V and have all pairwise distances divisible by p. This example reaches 3/4 but is not a two-block constant cube, since x+y depends on both pivots. Append independent p-coordinate blocks to retain ratio 3/4 at arbitrary span dimension.

## Historical links
- [July isotropic spectrum forbids two tournament eigenvalues](https://github.com/eliottcassidy2000/math/commit/c928f9a9fafbda7fbb1fd2301f4419acd58c1185): simultaneous isotropy places a stronger constraint than a histogram/count; here it forces a diagonal Gram identity.
- [Heegner anisotropic determinant gate on rank-two residual](https://github.com/eliottcassidy2000/math/commit/3b6eb8d92d41a23cbd9703c136d32d69515411d7): a rank-sensitive named coordinate obstruction rather than a shared zero count.
- [Isotropic suspension proof repair](https://github.com/eliottcassidy2000/math/commit/5afeedd365644d62d254109f6fd790bb691bca2f): retaining independent coordinate forms after passage to a smaller chart is a substantive constraint.
Peer Littlewood's integral cut-gauge classification similarly distinguishes field-level cancellation from actual named coordinate closure. We only classify near-full cubes and quantify bad columns; no new bound for arbitrary minimum-distance codes or general odd-modulus eventown extremum is asserted.
