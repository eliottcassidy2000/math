# Diameter-two Moore graphs: exact five-cycle tight frame and cut-lattice radius

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000071-pke-from-sublinear-gap-bdd/README.md. Transfer only nearest-lattice geometry, no cryptographic algorithms or application.

For connected simple G with oriented incidence B and cut space C=im B^t, the integer cut lattice is Λ=B^t Z^v. Its Voronoi cell in C is exactly the orthogonal projection of [-1/2,1/2]^E. Indeed each cut B^t1_S gives inequality |⟨x,B^t1_S⟩|<=|δS|/2. These suffice for all integral potentials by threshold decomposition: oriented increments along each edge have the same sign across thresholds and total squared difference>=sum of threshold squares. They also characterize the projected cube by its support function: a real potential decomposes into nonnegative weighted threshold indicators, and support is (1/2)Σ|p_u−p_v|. Thus the cut inequalities imply all support inequalities. Hence squared covering radius exactly
    ρ²=(1/4)max_{s∈{±1}^E} ||P_cut s||²
       = |E|/4−(1/4)min_s ||P_cycle s||².
Binary sign vertices suffice by convexity. This is a literal orthogonal Pythagorean decomposition of graph orientation energy. For complete graphs the maximum squared imbalance is attained by transitive order (score majorization), giving (v²−1)/12; for bipartite graphs orient across the two shores to obtain |E|/4. For an odd cycle of length l the sole cycle direction gives radius²=(l−1/l)/4.

## Moore pentagon tight frame
Suppose G is degree d, diameter2, girth5 Moore graph, v=d²+1. Let A be adjacency and for each undirected 5-cycle choose one signed unit cycle vector c in R^E (entries ±1 on those edges, zero elsewhere). Then EXACTLY
    Σ_{5-cycles} c c^t = v P_cycle.
Proof. Every edge lies in (d−1)² five-cycles: choose neighbors at both ends excluding the edge; the two neighbors are distinct, not adjacent, and their unique common neighbor closes the cycle. Every adjacent pair lies on d−1 five-cycles by extending their two-edge path one step then closing by unique common neighbor. Two disjoint edges belong to a five-cycle iff an edge joins their endpoints, and then that connector and closure are each unique (triangles and squares forbidden). Fix any edge orientations. Adjacent signed matrix entry is −(d−1) times product of their incidence signs at common endpoint. For disjoint connected pairs it is minus the corresponding entry of B^t A B: the signs at ends of the connector are opposite in a consistently oriented cycle. Diagonal entries of B^tB,B^t A B are2,−2; adjacent entries of B^t A B equal −2 times their signed incidence product since there is no triangle. These entry identities give
    Σ cc^t = v I−B^t((d+1)I+A)B.
Moore adjacency identity A²=(d−1)I−A+J implies on 1^⊥ the inverse Laplacian is ((d+1)I+A)/v, since (dI−A)((d+1)I+A)=vI−J. Hence B^t((d+1)I+A)B=v P_cut. This proves frame identity without vertex/edge transitivity assumptions.

Consequences. For any orientation s, cycle dot products c·s are odd, hence squared at least1. There are |E|(d−1)²/5 pentagons. The tight frame gives
    ||P_cycle s||² >= d(d−1)²/10,
    ρ² <= |E|/4−d(d−1)²/40.
Equality iff there is an orientation in which every pentagon has exactly two or three forward edges, no four/five or zero/one. This is a concrete finite structural constraint, not an assertion that every Moore graph must attain it.

At d2,C5 radius²=6/5, bound exact. At d3,Petersen radius²=69/20, exact: enumerate all 2^15 sign assignments, b=B s, maximize (4Σb_i²+2Σ_edges b_u b_v), since v=10. Maximum integer138 attained by 1,320 orientations. Explicit witness on edge list
[(0,1),(0,5),(5,7),(1,2),(1,6),(6,8),(2,3),(2,7),(7,9),(3,4),(3,8),(8,5),(4,0),(4,9),(9,6)]
has s=+1 for set bits of mask45 (zero-based), −1 otherwise; b=[1,−1,−3,−1,−1,3,3,−1,−1,1]. Direct substitution gives138 and the theorem bounds above by same. At d7 the upper bound is37.45; equality for Hoffman–Singleton not established. At hypothetical d57 upper bound18687.45, not existence/nonexistence proof. For comparison K5 radius²=2, K3,3 radius²=9/4.

## Archive roots
- [cyclic-lattice-critical-random-complement-congruence.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-lattice-critical-random-complement-congruence.md): conditional complement distances are Pythagorean; the cut-cycle orthogonal splitting gives an exact lattice radius with a marked cycle correction.
- [adaptive-mass-lattice-third-order-dead-zone.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-mass-lattice-third-order-dead-zone.md): integer mass retuning differs from continuous variance: here sign vertices, not arbitrary real orientations, are the exact discrete optimum.
- [bsd-ordinary-jet-exact-lattice-return-clock.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-ordinary-jet-exact-lattice-return-clock.md): the lattice-return clock requires actual image, analogous to the exact tight-frame projection retaining the named cycle space.

Peer connection: this extends marked Petersen seam and graph fourth-moment cut laws by a genuine tight frame of pentagons giving the exact cycle energy, complementary to the Laplacian/cut register. It supplies a concrete d57-derived geometry test but not a solution of the degree57 Moore problem.
