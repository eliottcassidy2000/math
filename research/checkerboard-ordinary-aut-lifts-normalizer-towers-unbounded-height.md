# Ordinary automorphism towers lift arbitrary block-normalizer towers, with unbounded height

2026-12-21. Extends the [mixed multiple slots](https://github.com/eliottcassidy2000/math/blob/9413784faa0a90bb29c3679d9f3f4b88e14a8fbd/research/euler-checkerboard-mixed-multiple-parallel-slots.md) and [many-block one-step completion](https://github.com/eliottcassidy2000/math/blob/6354800876b316d1f9a097dd8ef039b2ca191346/research/euler-checkerboard-many-block-one-step-completion.md). The permutation group on the tensor blocks need not initially be trivial or full. All statements concern actual ordinary automorphisms of finite groups, not a geometric lattice construction, and do not encode halting.

## Exact normalizer-tower lift, including binary planes

Let U=F2², V=direct sum of n>=2 marked blocks V_i of dimensions d_i>=2, Z=U⊗V. Let P be the class-two binary group on Z×U×V with multiplication
```
(z,u,v)(z',u',v')=(z+z'+u⊗v',u+u',v+v').
```
Write B=∏ GL(V_i), Σ=∏_d S_{m_d}, where m_d counts dimension-d blocks. For ANY permutation subgroup H<=Σ, let W_H=B⋊H act by its block matrices on V and let G_H=P⋊(GL(U)×W_H).
Then the ordinary inner embedding of G_H in Aut G_H identifies the latter with
```
                 Aut(G_H) = G_{N_Σ(H)}.
```
In particular the full ordinary tower is exactly the normalizer tower of H inside the finite permutation group Σ. Its order at every rung is 2^(2+3dim V) * 6 * (∏ |GL(V_i)|) * |H_i|. It stops precisely when H_i is self-normalizing in Σ. This requires no classification of outer automorphisms of GL_d(2), even d=2.

### Proof
Each GL_d(2) has trivial normal 2-core by the nonzero fixed-vector argument: a finite 2-group acting on the nonzero vectors of a binary space has a fixed vector by odd cardinality, and a normal subgroup's fixed space is invariant under GL_d. Any normal 2-subgroup of W_H intersects B trivially and commutes with B; the centralizer of B inside W_H is trivial, since a nontrivial block permutation moves the factors and each factor has trivial center. Thus P=O2(G_H) is characteristic. Its center and commutator subgroup both equal Z. In P/Z the square of (u,v) is u⊗v, so the square-zero set is exactly the union of the two shores. Their dimensions 2 and dim V>=4 distinguish them intrinsically.

The induced quotient L=GL(U)×W_H acts faithfully on P/Z=U⊕V. Every compatible pair of linear maps (a,b) must normalize the image. The first a is already inner; the second lies in N_GL(V)(W_H). Conversely every such b induces a genuine automorphism of the multiplication law and quotient action. We now calculate this normalizer without simple-group classification:

**Rank-one generation:** the elements w in W_H for which rank(w-I)=1 generate exactly B. A nontrivial block permutation moves a cycle of at least two d-dimensional blocks, whose fixed vectors have dimension at most d; the rank is at least d>=2. An element of B has rank one exactly when a single block is altered by a transvection. Over F2 these generate GL(V_i) by elementary row additions. Thus B is intrinsically recovered from the linear W_H action by rank, not merely by its abstract factor type.

Any normalizer of W_H therefore normalizes B. The irreducible B-submodules of V are precisely the individual V_i: they are irreducible and pairwise nonisomorphic as B-modules due to the independent actions. So the linear normalizer of B is B⋊Σ. Inside this group, normalizing W_H is equivalent, after quotienting by B, to normalizing H in Σ. Hence N_GL(V)(W_H)=B⋊N_Σ(H).

After removing the resulting outer map and the first inner linear map, an automorphism induces the identity on P/Z and therefore on Z by the bracket. Faithfulness forces the identity on L. The remaining core action is a central shear, and modulo inner core shears it must be L-invariant. The V-source summand is U⊗(End(V)/<I>), with no GL(U)-invariants; the U-source summand is (End(U)/<I>)⊗V, with no B-invariants. Both vanish, so an inner core map removes the shear. An automorphism fixing the core itself gives a Z-valued cocycle of L. The normal C3 in GL(U) acts fixed-point freely on Z; averaging its restriction kills that cocycle by an inner map, after which all remaining values must be C3-fixed and hence zero. Since L has trivial center and Z has no invariants, G_H is centerless. This proves the asserted ordinary automorphism identity, including the inner embedding.

## An explicit unbounded-height family

Take m>=2, n=2^m, all V_i binary planes, and let H0=<c> be the regular cyclic translation group C_n on the n block names. Its normalizer tower H_{i+1}=N_{S_n}(H_i) remains within the standard Sylow 2-group Q_m of the binary rooted tree. Indeed the regular cycle has a unique invariant partition into blocks of each size 2^j, namely cosets of its unique subgroup of that size. Each H_i<=Q_m preserves every such partition and contains c. A normalizer must preserve these unique partitions too, hence is in Q_m. If H_i is proper in Q_m it is strictly contained in its Q_m-normalizer by the finite p-group normalizer condition. The terminal group is exactly Q_m.

Now let E=C2^(n/2) be the elementary abelian bottom pair-swap subgroup of Q_m. On its coordinates c acts by a full cycle of length n/2, so over F2 E has a single unipotent Jordan block. Its c-invariant subspaces form a unique full flag E_t (dimension t, 0<=t<=n/2), since F2[x]/(x^(n/2)-1)=F2[x]/((x-1)^(n/2)). The quotient Q_m/E is a 2-group acting linearly on E, and hence has an invariant complete flag (find an invariant line by odd-orbit counting and induct on the quotient). As it contains the cycle action, this must be the unique c-flag. Every step quotient of the flag is acted on trivially over F2.

Initially H0∩E=E_1, generated by the simultaneous half-period swap c^(n/2). If H_i∩E=E_t, then exactly H_{i+1}∩E=E_(t+1) until E is full. For the upper bound, a bottom element v normalizing H_i must have [v,c]=(1-c)v in E_t, so v lies in E_(t+1). Conversely for every v∈E_(t+1) and every h∈H_i, [v,h]=(1-h)v lies in E_t, because each flag quotient is trivial. Hence v normalizes H_i, proving equality.

Therefore **the ordinary tower of G_{C_(2^m)} has at least 2^(m-1)-1 strict rungs**, with exactly one new bottom bit at each of those rungs. This is an exponential lower bound in m and an unconditional sequence of actual finite centerless groups with unbounded ordinary automorphism tower height. It is not merely a mixed automorphism/extension system. The tower still stops, since all rungs lie in Q_m; no halting equivalence or infinite ordinary orbit follows.

Small exact examples (normalizer orders; multiply each by the common G_H base order 2^(6n+2)6^(n+1)):
```
n=4:  4 -> 8
n=8:  8 -> 32 -> 64 -> 128
n=16: 16 -> 128 -> 256 -> 1024 -> 4096 -> 8192 -> 16384 -> 32768
```
The last two were replayed by explicitly enumerating Q_m (binary block permutations), testing conjugates of a generating set for membership, and adding normalizer generators until closed. For these m the bottom-flag lower bound is attained; a uniform exact length formula for larger m is not asserted.

## Connections in the atlas
* [Mixed tensor-leg module normalizer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/mixed-dual-tensor-register-normalizer.md) completes in one step for its full simple-factor base. Here the missing subgroup of block permutations becomes a new independent ordinary normalizer rung, rather than being added all at once.
* [248-contact actual ordinary tower](https://github.com/eliottcassidy2000/math/blob/95c01d03fda79cfffc9d85b2f44af81a5d7190fd/research/hadamard-248-contact-checkerboard-first-two-automorphism-rungs.md) uses a binary square map to distinguish shores. The same square map survives arbitrary block permutation restrictions. It now couples to an intrinsic rank-one test, avoiding ambiguity from equal block dimensions.
* [Balanced slab matching refresh](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-matching-refresh-and-lucas-parity.md) and [Angry Bird dyadic carry](https://github.com/eliottcassidy2000/math/blob/8e095a72ea1551bc4de7e895aa36b830b5eced09/research/angry-bird-triangle-tree-exact-dyadic-preperiod.md) retain exact marked binary transitions. The new flag is the cyclic Pascal/Jordan register: one bit released per actual Aut step, not a prescribed extension. On the same binary labels the block tree is a natural 2-adic refinement, while the normalizer step has a finite stopping certificate.

This gives a route toward the earlier automorphism-tower computation question: arbitrary finite subgroup-normalizer behavior can now be compiled into actual ordinary automorphisms of a centerless class-two core extension. The finite normalizer universe still imposes an explicit termination bound, so a halting compiler would need to remove or grow that universe intrinsically.
