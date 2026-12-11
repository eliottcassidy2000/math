# The Petersen incidence operator reads the Nim value of a Segre marking

Start from any five labels on a norm circle defining a losing pentad. Write their labels $v_1,\ldots,v_5$. Every proper, nonempty subset has nonzero XOR, so their span has dimension four. Its ten pair sums identify the ten edges of $K_5$ and the ten positions of a Petersen piece in the second shell. The [incoming Segre cubic theorem](../segre_cubic_petersen_defect_lattice_and_projective_flop_radius_20261211.md) labels its ten nodes by the same edges after a five-point marking. Each resolution choice is a binary graph $G$ on the five labels. In this marking projectivity is equivalent to $G$ being a threshold graph. Which part of this geometry can a Nim measurement see?

## The clique and rectangle give the entries of one matrix

Let $X$ be a five-element set. There are twelve unoriented spanning pentagons on $X$. Each pentagon and its complement give the two edge orbits of one cyclic subgroup of order five acting on $X$. The resulting set $\mathcal H$ has **six** elements. For each edge $e=ij$ of $K_X$, form two structures on these six elements.

* Let $M_e$ pair the elements of $\mathcal H$ exchanged by transposition $(ij)$.
* Let $R_e$ be the complete bipartite graph across the two orbits of a 3-cycle on the three points $X\setminus e$. Both generators of this 3-cycle subgroup give the same partition.

**PROVED.** Each $M_e$ is a perfect matching, the ten $R_e$ give all ten unordered $3+3$ partitions, and
$$
                   M_e\subset R_f
              \quad\Longleftrightarrow\quad
                   e=f\ \text{or}\ e\cap f=\varnothing .
$$
In particular the matrix of matching–rectangle containment is $B=I+A_P$, where $A_P$ is Petersen adjacency. This uses no ordering of the original five points or of the six subgroups.

**Proof.** The normalizer of a five-cycle is the affine group $x\mapsto ax+b$ on five points: a normalizing permutation is determined by the image of one point and the conjugation exponent of the cycle. It has order 20, no 3-cycle and no transposition (a nonidentity affine map fixes at most one point). Hence a transposition on $X$ moves all six subgroups and a 3-cycle has two orbits of three. The transposition $(ij)$ commutes with the complementary 3-cycle. It must exchange the two orbits, since a fixed-point-free involution cannot preserve an odd-size orbit. Thus $M_e\subset R_e$.

The $S_5$ action on $\mathcal H$ is sharply 3-transitive. Indeed it is faithful: its kernel is normal in $S_5$ and contained in a subgroup of order 20, so is trivial. The cyclic subgroup fixing one point of $\mathcal H$ acts freely and transitively on the remaining five (a normalizer has only one order-five subgroup). The point stabilizer acts there faithfully as the full order-20 affine group, sharply 2-transitive. Consequently $S_5$ acts transitively on the ten $3+3$ partitions. Equivariance proves the ten $R_e$ are all different. A perfect matching lies across exactly $2^3/2=4$ partitions, by choosing one endpoint of each matched pair. The stabilizer of $e$ acts transitively on its three disjoint edges and on its six incident edges. Thus the four partitions containing $M_e$ must be $R_e$ and those indexed by the three disjoint edges. In particular all ten matchings are distinct.

## What one iteration sees; what two recover

For a marked graph $G$ write $p(G)=|E(G)|\bmod2$, $\partial G$ for its set of odd-degree vertices and $\delta S$ for the cut of $S$. Addition of graphs or vertex sets is symmetric difference. On binary edge arrays,
$$
 BG=p(G)\,\mathbf1+\delta\partial G,\qquad B^2G=\delta\partial G,
 \qquad (I+B^2)G=G+\delta\partial G.
$$
Indeed at edge $ij$ the $B$ sum includes that edge and all disjoint edges. The omitted incident edges have total parity $(\partial G)_i+(\partial G)_j$. Every cut on five vertices has even size and $\partial\delta S=S$ for every even-size $S$. The full graph is Eulerian and has ten edges. This proves all three identities. In particular $B^3=B^2$, $B$ has rank five and $B^2$ has rank four. Its stable image is the cut space. The characteristic-two transient consists of a two-step chain and four one-step chains on the six-dimensional complement.

The ordinary Nim value of the ten marked heaps is $\sum_{i\in\partial G}v_i$. Every such even subset represents a different field element: the only label relation uses all five points, an odd set. Thus $B^2$ gives the full four-bit Nim value and $B$ gives exactly one additional bit, $p(G)$. A Seidel switch at a vertex set $S$ toggles its cut. Each of the 64 switching classes of size 16 contains exactly one losing graph, its Eulerian representative $(I+B^2)G$, and realizes each of the 16 Nim values exactly once. The measurement and switch operations act directly on the ten marked nodes. Projectivity additionally depends on which graph lies in the measurement fiber.

## The projectivity information lost by the five measured bits

**FINITE-EXACT.** For any fixed syndrome $\partial G$ and fixed parity, there are 32 marked graphs. Their distances in single-node flips to the nearest projective marking are as follows. The row depends on the number of odd vertices by $S_5$ symmetry.

| Number of odd vertices | Edge parity | Distance 0 | Distance 1 | Distance 2 | Distance 3 |
|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 2 | 30 | 0 | 0 |
| 0 | 1 | 20 | 0 | 0 | 12 |
| 2 | 0 | 18 | 2 | 12 | 0 |
| 2 | 1 | 8 | 24 | 0 | 0 |
| 4 | 0 | 2 | 30 | 0 | 0 |
| 4 | 1 | 8 | 24 | 0 | 0 |

Exactly 52 of the 64 switching classes contain a projective representative. Each excluded class has a unique Eulerian representative, a pentagon. All 15 other elements in each excluded class lie one physical flip from projectivity. A pentagon itself needs three flips. The quotient metric (minimum flips after free switches) on the twelve excluded classes has a different geometry: each class lies four from its complementary pentagon, and two from all ten other pentagons. Up to a factor of two, this is the vertex metric of the six-dimensional cross-polytope. Its six opposite pairs are exactly $\mathcal H$, so the six-set in the containment theorem is recovered directly from the projectivity obstruction.

These counts use the full set of $2^{10}$ marked graphs. The replay removes isolated or dominating vertices to test the threshold condition, calculates distances by breadth-first search, and calculates the switch distance independently by minimizing over all sixteen cuts. It constructs the six subgroups from the pentagons and checks all 100 matrix entries under literal permutations. Run `python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/segre_switches.py`. [Incoming projectivity criterion and its geometric hypotheses](../segre_cubic_petersen_defect_lattice_and_projective_flop_radius_20261211.md) · [Norm-circle interpretation of the pair labels](KURATOWSKI-SHELLS.md)

## Integer counts recover what binary counts lose

On the six objects the ordinary dot product of the matching and rectangle indicators is $1$ or $3$, since exactly one or three matching edges cross a balanced $3+3$ cut. Subtracting one and dividing by two gives $B_{ef}$ exactly. Thus plain incidence counts reduced modulo two **before** this normalization are identically one; retaining their residues modulo four recovers the entire Petersen matrix.

**PROVED.** On integral signed edge arrays, $B$ is injective and its cokernel is
$$
       \mathbb Z/8\ \oplus\ (\mathbb Z/2)^4 .
$$
A proposed reading $y\in\mathbb Z^{10}$ occurs exactly when $4(A_Py)_e\equiv\sum_f y_f\pmod8$ at each edge. Then $x_e=(4(A_Py)_e-\sum_f y_f)/8$ is its unique preimage. If input bits are required, each recovered coordinate must additionally be zero or one.

Two adjacent Petersen vertices have no common neighbor and two distinct nonadjacent vertices have one. Hence $A_P^2=2I-A_P+J$, with $J$ the all-ones matrix, and $B^{-1}=A_P/2-J/8$. Its denominators have least common multiple eight. The constant vector gives eigenvalue 4 for $B$ and on its complement $B^2=B+2I$. The roots there are 2 and $-1$, with multiplicities five and four by the trace. Thus $|\det B|=128$. The binary rank five proved above gives five even invariant factors. Their product is $2^7$ and their maximum is eight by the inverse formula, forcing $2,2,2,2,8$. In particular every odd characteristic recovers the entire marked edge array in one reading.

The stabilization at two updates fits a general rule. For the two-subsets of any $n$-set, $n\ge3$, define $B_n=I+A_{KG(n,2)}$ by the same disjointness test. For every $k\ge1$,
$$
 B_n^k G
 = {\binom n2}^{k-1}p(G)\,\mathbf1 + n^{k-1}\delta\partial G
 \quad\text{over }\mathbb F_2.
$$
The zeroth scalar power is one. The one-step identity follows by omitting incident edges as above. Each even-set cut has even edge count, the full graph has constant boundary, and $\delta\partial\delta S=n\delta S$ for every even $S$. Thus the stable readings at $n\equiv0,1,2,3\pmod4$ are respectively zero, the Nim boundary cut, total parity alone, or the full first reading. Five is the first nondegenerate pair-disjointness universe whose stable reading isolates the four-bit Nim value in this way.

## The pentagons span a five-simplex and distinguish two four-bit spaces

Let $L$ be the integral relation lattice of the ten Segre curves. In the five-point marking it consists of integer edge arrays with signed sum zero at every vertex of $K_5$. The primitive lattice $L$ has rank five, determinant 162 and precisely thirty shortest vectors of squared length four (the signed alternating squares). These assertions follow from the incoming integral Petersen lattice theorem. [Integral relation lattice and determinant](../segre_cubic_petersen_defect_lattice_and_projective_flop_radius_20261211.md#integral-petersen-eigenspace-and-its-shortest-relations)

**PROVED.** Choose either of the two $A_5$-orbits of six spanning pentagons. Its sign arrays $x_C=\mathbf1-2\mathbf1_C$ belong to $L$ and form the six vertices of a centered regular five-simplex. Changing the orbit negates every vertex. If $S=\sum_C\mathbb Z x_C$, then
$$
       [L:S]=16,\qquad L/S\simeq(\mathbb Z/2)^4 .
$$
Moreover each nonzero coset has exactly two shortest representatives. They are $\pm(x_C+x_{C'})/2$ for a unique pair of distinct simplex vertices. Thus the endpoints farthest from projectivity generate the simplex, and its edges index **all** the shortest integral relations.

The stabilizer of a pentagon on the five labels is the even dihedral group of order ten (every reflection is a double transposition). Multiplication by two in coordinates on the five-cycle is an odd permutation exchanging the pentagon with its complement. Therefore each $A_5$ orbit chooses exactly one representative for each of the six complementary axes. The stabilizer contains a five-cycle transitive on the other five axes. Every edge occurs exactly three times in the six pentagons, since $A_5$ is transitive on the ten edges and there are thirty incidences. The six sign arrays sum to zero, each has squared norm ten, and their pairwise inner products are constant by the previous transitivity. That constant is $-2$. The determinant of the Gram matrix of any five is $2\cdot12^4=41,472$, proving the index. All six reduce to the all-ones array modulo two. Since their reduction has dimension one in the five-dimensional reduction of the primitive lattice $L$, at least four invariant factors are even. Index 16 forces all four to be two.

For the coset identification, reduction realizes $L/2L$ as the even-edge-count Eulerian graphs on five labels. Indeed vertex sums vanish, as does the sum of all edge coefficients (sum all five vertex equations over the integers and divide by two). The resulting binary space has dimension five and $L$ is primitive. Thus $L/S$ is this binary space modulo the full graph. An even selection of the six axes maps to the sum modulo two of its selected pentagon indicators, modulo the full graph. This is independent of the global orbit choice; it is equivariant even under odd label permutations because a simultaneous complementation cancels on any even selection. The full six-set maps to the full graph. Every other nonzero selection, up to its complement, has size two, and the two distinct, noncomplementary pentagons produce neither zero nor the full graph. This gives the canonical description
$$
      L/S\ \simeq\ \{u\in\mathbb F_2^{\mathcal H}:\sum u=0\}/\langle\mathbf1\rangle .
$$
The integer vector $(x_C+x_{C'})/2$ reduces to the complement of this pair's binary sum, hence represents its class. Its squared norm is four by the Gram calculation. These are all 30 shortest vectors, so each nonzero coset has precisely the two stated signs. Their pairwise dot products under the selected signs are $3|e\cap f|-2$ for $e,f\in\binom{\mathcal H}{2}$. In particular disjointness on the six axes can be read off from the integer lattice metric.

There are now two genuinely different four-bit spaces on the same ten nodes. The ordinary point-label Nim sum is the even subspace on **five** labels. A transposition has rank one after subtracting the identity on it. On $L/S$ that same transposition exchanges three disjoint pairs of **six** axes. The image of its difference on even words consists of the paired patterns $(a,a,b,b,c,c)$ with $a+b+c=0$. Modding out the full six-word leaves this image two-dimensional. Thus the two 16-element spaces cannot be identified equivariantly under permutations of the original five labels.

The six-set also recovers a Platonic marking. In the rotation group $A_5$ of an icosahedron its six subgroups of order five are the six opposite-vertex axes. To recover the twelve individual vertices one must keep a directed generator: one of the two order-five conjugacy classes has twelve elements, and a generator and its inverse orient the same rotation axis in opposite directions. Forgetting direction sends each pair to one pentagon. Each conjugacy class therefore gives a six-pentagon orbit in the construction above. The twelve *undirected* pentagons themselves have two $A_5$ orbits, whereas the icosahedral vertices form one orbit. This identifies the precise extra choice needed to pass from the five-point marking to a three-dimensional regular solid. [Icosahedral and dodecahedral rotations](../prime_cycle_surfaces_20261207/PRIME-LINKS.md)
