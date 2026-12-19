# The tagged carry tower terminates exactly at omega

The [tagged bank construction](https://github.com/eliottcassidy2000/math/blob/ecd785bd55bb01d24a20de1124803d1e7e5bef59/research/automorphism-tower-infinite-pairwise-different-by-tagged-carries.md) has pairwise nonisomorphic finite stages. Its canonical limit is already complete: the tower height is exactly omega. It is important here that the limit is a *uniformly bounded-depth union*, not the unrestricted product of completed banks.

## Prefix stabilizers are the carry banks

Realize T_(n,n) as S_(k_n)^(2^n) semidirect W_n, where W_n acts on the leaves of a binary rooted tree of depth n as its full automorphism group. Write v_j for the length-j all-zero prefix. Within T_(n,n), the n-th bank at stage m is
```
K_(n,m) = Stab(v_max(n-m,0)).
```
Indeed the marked block and sibling blocks along the root-to-mark path have heights m,m,m+1,...,n-1 for m<n, and independent complete wreath factors as in the finite binary carry. Acting by conjugation, K_(n,m+1) induces its full automorphism group: the normalizer of the depth-(n-m) vertex stabilizer is its parent's stabilizer, the conjugation action is faithful because the full leafwise alternating socle is self-centralizing, and the source construction already accounts for the full abstract automorphism group and its order. The normalizer claim also follows from the fixed-vertex test below. Thus these embeddings realize the *canonical* tower, not just the abstract stages.

Let P=prod_n T_(n,n), P_m=prod_n K_(n,m). Inside P the omega-stage group is H=union_m P_m. It contains every supported completed factor T_(n,n), hence also the full direct sum of the completed factors, but not all of P.

## Tags still work in the union

The supported leafwise alternating socle A_(k_n)^(2^n) is a minimal normal subgroup of H. It is minimal because the entire supported n-th factor is already present in H and acts transitively on its simple constituents. For any nontrivial normal subgroup of H choose a nontrivial coordinate of an element and commute it with an element of that coordinate's supported socle. The commutator can be made nontrivial since the socle is self-centralizing in T_(n,n). The normal closure of that commutator contains the supported socle. This also shows that there are no untagged minimal normals. Thus the n-th socle is characteristic, its centralizer consists of elements with that coordinate trivial, and the double centralizer is exactly the supported T_(n,n).

An automorphism of H now acts coordinatewise. On each supported factor it is inner by completeness. Choose the unique conjugating element g_n there; normalizing any h by its commutators with supported factors shows its n-th coordinate must transform by the same conjugation (any difference centralizes the full supported centerless group). Therefore Aut(H) identifies with N_P(H), and inner automorphisms correspond to H. The center of H is trivial, again by the supported groups.

## One product bank detects the normalizer

Suppose g in P normalizes H. In particular g P_0 g^(-1) lies in H. There is a *uniform* integer M such that
```
g_n K_(n,0) g_n^(-1) <= K_(n,M) for every n.
```
Otherwise choose distinct, arbitrarily high indices n with one leaf-stabilizer element at each whose conjugate escapes progressively deeper K_(n,M). Indices can be taken distinct because each fixed bank has finite height. Their chosen coordinates give a single element of the unrestricted product P_0 whose image is not in any P_M, a contradiction.

For n>M+1 the conjugated K_(n,0) is the stabilizer of leaf g_n(v_n). At any positive depth d, a full binary-tree leaf stabilizer fixes precisely the vertex on its leaf path and that vertex's sibling: it fixes the path and hence those siblings; on every earlier diverging sibling subtree it acts as the full wreath group, moving all vertices at later levels. Consequently, if that stabilizer fixes v_(n-M), the leaf lies below its parent v_(n-M-1). Hence g_n fixes v_(n-M-1) and belongs to K_(n,M+1). Small banks already satisfy this. Therefore g belongs to P_(M+1) and N_P(H)=H. This same fixed-vertex argument for a whole marked block gives the finite normalizer assertion used above (the stabilizer is full inside the block as well).

The proof gives the sharp *one extra stage* in the pointwise implication: take a swap of the two depth-(n-M) siblings inside their common parent. It does not fix the marked depth-(n-M) vertex, but its conjugate leaf stabilizer still does. Ordinary abstract group type obscures this distinction, just as the [dihedral finite-precision comparison](https://github.com/eliottcassidy2000/math/blob/8770564cf4ce089a65a702bc259e10c9d13ea945/research/automorphism-towers-marked-dihedral-wedge-limits.md) loses the marked representative. This result uses an infinite starting group and does not settle either open finite-group question.
