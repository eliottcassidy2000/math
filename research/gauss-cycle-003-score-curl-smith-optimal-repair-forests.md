# Complete-graph score/curl defect and exact repair forests

Cycle 18/223, directory 000003: implementation topic excluded. Standalone integral graph lattice.

Orient all edges of K_n by a reference order; allow arbitrary antisymmetric edge labels x_ij in Z/M, not only tournament signs. Read all scores d_i=sum_j x_ij and all rooted triangle curls c_ij=x_0i+x_ij-x_0j. Then additionally read actual edges in any marked undirected graph F on the same n vertices. Let g=gcd(n,M), c=#components(F) and s_1,...,s_c component sizes.

## Exact ambiguity count
For every feasible set of reads, the number of compatible edge labelings equals 1 when c=1, and otherwise
g^(c-2) gcd(g,s_1,...,s_c).
Without added marks it is g^(n-2).

Proof: differences between compatible labelings obey all rooted curls zero, hence are gradients x_ij=t_j-t_i with t_0=0. Zero row sums give n t_i=sum_j t_j for all i; at i=0 this forces sum=0, so every t_i lies in annihilator of n, isomorphic to Z/g. Each marked edge enforces equality of its endpoint potentials. Root component has potential zero, all remaining components have free potentials z_a in Z/g subject to sum s_a z_a=0. The image of this one homomorphism has size g/gcd(g,s_nonroot); gcd with root size is the same since g|sum s_i=n. Kernel size is the stated formula.

For g>1 exactly n-2 actual marks are necessary and sufficient to remove ambiguity. F must be connected or have exactly two components with sizes coprime to g. With n-2 edges, it must therefore be a two-tree forest and its component size s must satisfy gcd(g,s)=1; choosing a singleton and arbitrary spanning tree on remaining vertices suffices. Exact number of optimal named banks:
(1/2) sum_{1<=s<n, gcd(s,g)=1} C(n,s) s^(s-2) (n-s)^(n-s-2),
with the one-vertex factor defined as one. This is Cayley's formula on each shore. Examples n=4,M=2: 12 banks; n=5,M=5: 110; n=6,M=6: 750. If g=1 no extra marks needed.

## Integral comparison
Coordinates (root edge potentials, rooted triangle curls) are a unimodular transformation of the edge lattice. In these coordinates the scores at nonroot vertices have linear coefficient sign-equivalent to n I_(n-1)-J. Its cokernel is (Z/n)^(n-2): generator differences f_i=e_i-e_1 satisfy n f_i=0, while the first relation is e_1=sum f_i. Hence the ambiguity is exactly the modular shadow of the complete graph's critical group, and the forest classification retains named component sizes rather than solely rank. This result is for arbitrary anti-symmetric labels, not the literal number of binary tournaments in a score/curl fiber.

## Archive joins
- [Haar clock harmonic lattice phase](https://github.com/eliottcassidy2000/math/commit/69213176300deb75f08016f2ed80406bb7fbc477): the integer residue survives the real mean calculation, like the g-phase after score and curl gluing.
- [Common-chart Frobenius forest and torsion](https://github.com/eliottcassidy2000/math/commit/37a7059334493138fedbdc6d01a7974a6e05b860): tree edges determine relative data but flat edges leave torsion. Here exactly two components can still suffice, with a coprime size condition.
- [July confluent Vandermonde score wall](https://github.com/eliottcassidy2000/math/commit/2aaa79b9ff3305a0b7d8c7cfd34317974db51bf2): same scores are an algebraic collision wall, rather than all tournament orientations being determined by them.
- Peer balanced-cut potential residual: splitting off a potential on symmetric weights is complementary to our anti-symmetric curl kernel, which retains arithmetic torsion instead of a real variance.
