# The two mixed triangles at six vertices and the packing relation on their shared edge

At six vertices there are two answers to the size-five analogy. Keeping the black loops gives three internally symmetric triangles, all on converse-pair nodes. Keeping mixed nodes gives two internally symmetric triangles, both blue and both sharing the edge between two distinct 29-path tournaments. That edge realizes an elementary exchange between pentagons and disjoint triangle pairs. It generates the full fixed-order lattice of differences invisible to the Hamiltonian count, even when the whole diagonal packing polynomial and score sequence must agree.

## What counts as an internal symmetry

Use the inherited converse-merged antipodal-line graph. A tiling records a tournament with a distinguished Hamiltonian path. A literal line pairs a tiling with the complement of its free bits. Path reflection fixes blue tilings and pairs the black lines. Write the weight between nodes as $(B,Q)$, where $B$ counts literal blue lines and $Q$ counts reflection pairs of black lines. A mixed node has both blue and black incidences. A converse-pair node has even tiling mass and blue degree zero. Both colors are undirected. A loop contributes twice to its incidence degree. See [the paired-black construction](../merged_metagraph_black_quotient_bridges_20261020/README.md) and [THM-796, three-sorted incidence, §4](../../../01-canon/theorems/THM-796-three-sorted-recursive-tiling-line-node-incidence.md).

Here an internally symmetric clique has one common loop weight and one common off-diagonal weight. This is equivalent to invariance of its induced two-color multiplicity table under every permutation of its nodes. The definition forgets vertex masses and external incidences. For the looped-black calculation we additionally require a positive black multiplicity on every loop and side. A triangle in *support* requires only a positive multiplicity on the three sides in the specified graph.

## The two realizations of a three-node group

**FINITE-EXACT.** The size-five nodes of masses 11 and 13 each carry a single paired-black loop, and a single paired-black line joins them. At size six the eight nodes with paired-black loops are all converse pairs. Their black support contains 31 triangles. Exactly three have full internal permutation symmetry. Each has one paired-black line on every loop and side, with zero blue lines there.

| Session 67 mask labels | October 20 atlas node IDs | October 20 least masks | Merged tiling masses | Hamiltonian counts of the classes |
|---|---|---|---|---|
| 1, 2, 9 | 8, 12, 5 | 9, 20, 5 | 30, 46, 38 | 15, 23, 19 |
| 1, 9, 10 | 8, 5, 22 | 9, 5, 41 | 30, 38, 62 | 15, 19, 31 |
| 2, 9, 22 | 12, 5, 16 | 20, 5, 26 | 46, 38, 58 | 23, 19, 29 |

For the first triangle the internal paired-black incidence degree at each vertex is four. The external paired-black degrees are 11, 19, 15. Thus every permutation preserves the interior and no nonidentity permutation of these three vertices extends to the whole weighted graph while preserving this triple.

There are ten mixed nodes at order six. They give 20 combined-support triangles, including 18 with blue on every side. None has paired black on every side. Precisely two mixed triangles have full internal permutation symmetry. Each of their sides consists of one blue line with no black, and all three vertices are loopless.

| Session 67 mask labels | October 20 atlas node IDs | October 20 least masks | Merged tiling masses |
|---|---|---|---|
| 4, 8, 19 | 24, 23, 1 | 50, 43, 1 | 29, 29, 17 |
| 4, 8, 847 | 24, 23, 17 | 50, 43, 32 | 29, 29, 5 |

The shared vertices both have mass 29 and blue degree 7. Their interactions with specific outsiders still differ. For example the Session 67 node of mask 9 and mass 38 receives one paired-black line from mask 4 and none from mask 8. The same pair of 29s can be condensed inside either blue triangle. This condensation would discard external incidence information in the full graph.

## Larger groups

**FINITE-EXACT.** The looped black cliques below require a positive black entry on every loop and side, with both colors tested for internal symmetry.

| Order | Nodes with black loop | Black support triangles on those nodes | Internally symmetric such triangles | Largest such symmetric clique of at least two nodes | Number at that largest size |
|---:|---:|---:|---:|---:|---:|
| 4 | 0 | 0 | 0 | — | 0 |
| 5 | 2 | 0 | 0 | 2 | 1 |
| 6 | 8 | 31 | 3 | 3 | 3 |
| 7 | 44 | 1,527 | 72 | 4 | 4 |
| 8 | 232 | 49,289 | 3,956 | 6 | 16 |

At order seven the Session 67 masks $(67,106,168,339)$ give a quartet with masses $(86,150,206,134)$. At order eight the masks $(5413,7708,10808,11833,11953,12068)$ give a sextet with masses $(746,1002,1078,1174,1094,1134)$. Every side and every loop in each example carries exactly one paired-black line. The order-eight sextet has full internal $S_6$ symmetry and six different masses.

The following table restricts vertices to mixed nodes. Monochromatic-support counts allow the other color to coexist. The internally symmetric column tests *both* colors, including loops, and includes every common nonzero side weight.

| Order | Mixed nodes | Combined-support triangles | Blue-support triangles | Paired-black-support triangles | Internally symmetric triangles |
|---:|---:|---:|---:|---:|---:|
| 4 | 1 | 0 | 0 | 0 | 0 |
| 5 | 5 | 4 | 0 | 0 | 0 |
| 6 | 10 | 20 | 18 | 0 | 2 |
| 7 | 84 | 870 | 0 | 472 | 24 |
| 8 | 173 | 3,910 | 2,707 | 103 | 1,286 |

Eight all-mixed black-support triangles at order seven also have black loops at all corners. None has full internal symmetry. At order eight there are two loopless mixed triangles with exactly one blue and one paired-black line on every side. The disappearance of blue triangles at odd order follows at every size from the bipartition by parity of the number of directed triangles. See [THM-790, blue parity law](../../../01-canon/theorems/THM-790-blue-parity-law-proved.md).

Across all merged nodes the same test gives a second distinction. Requiring the three tiling masses to agree rules out every internally symmetric triple through order six.

| Order | All combined-support triangles | Internally symmetric triangles | Internally symmetric with equal tiling masses |
|---:|---:|---:|---:|
| 4 | 0 | 0 | 0 |
| 5 | 12 | 2 | 0 |
| 6 | 335 | 11 | 0 |
| 7 | 38,963 | 5,133 | 2 |
| 8 | 8,166,839 | 3,093,380 | 207 |

The first equal-mass triples are the Session 67 masks $(62,166,620)$ of mass 154 and $(90,298,624)$ of mass 218. All six nodes have zero blue degree. Each triple is loopless, with one paired-black line on every side. Even the external **weighted** degrees agree inside either triple. Counting distinct outside neighbors breaks every nonidentity permutation: the triples have respectively $(60,62,55)$ and $(64,79,82)$ distinct outside neighbors, in the indicated mask order. At size seven one can therefore preserve masses, colors, external weighted degrees and the entire internal incidence table while still losing how the external lines are distributed among classes.

## Four smallest witnesses for 29 and a primitive packing exchange

**FINITE-EXACT.** The maximum Hamiltonian count through order five is 15. At order six the four ordinary classes below are all the 29-path witnesses. Every one has trivial automorphism group, score sequence $(1,2,2,3,3,4)$ and six directed triangles. The endpoint with merged mass 58 contains a class and its converse. Let $c_5$ be the number of directed pentagons and $q$ the number of unordered pairs of vertex-disjoint directed triangles.

| October 20 ordinary class | Merged node | Least ordinary mask | $c_5$ | $q$ | Sorted number of triangles through each vertex |
|---:|---:|---:|---:|---:|---|
| 20 | 16 | 26 | 6 | 1 | 2,2,3,3,3,5 |
| 36 | 16 | 58 | 6 | 1 | 2,2,3,3,3,5 |
| 29 | 23 | 43 | 6 | 1 | 2,2,3,3,4,4 |
| 32 | 24 | 50 | 4 | 2 | 2,2,3,3,4,4 |

On the shared blue edge between nodes 23 and 24, two pentagons give way to one additional pair of disjoint triangles, with the same number of triangles. Define
$
G_T(X,Y)=\sum_{\mathcal P}X^{|\mathcal P|}Y^{n-|V(\mathcal P)|}
$
over packings of vertex-disjoint directed odd cycles of length at least three, and $I_T(X)=G_T(X,1)$. On six vertices the only nonempty types are one triangle, one pentagon, or two disjoint triangles. Thus

\[
G_{24}-G_{23}=X^2-2XY,\qquad I_{24}-I_{23}=X(X-2).
\]

Both classes have the same full diagonal $G_T(2t,t)=t^6+12t^4+16t^2$. The odd-cycle formula gives $H=I(2)=29$. The earlier Hadamard-packing packet exhibits the same bivariate difference for a different pair at $H=17$. Here the relation sits on the exact common edge of the two mixed triangles and is visible within one smallest-witness family. See [THM-002, odd-cycle formula](../../../01-canon/theorems/THM-002-ocf.md), [the previous primitive exchange, §3](../packing_hadamard_flatness_20261117/README.md), and [THM-5270, diagonal packing lattices](../../../01-canon/theorems/THM-5270-delayed-choice-lattices-at-every-level-circulant-tournaments-mod-p-and-the-diagonal-forgets-most-of-the-packing-polynomial.md).

## The full lattice at every order

**PROVED.** Fix $n$ and $r=\lfloor n/3\rfloor$. In the additive group of integer polynomials, generate a subgroup $L_n$ by the differences $I_U-I_V$ for pairs of $n$-vertex tournaments having the same sorted scores and identical diagonal packing polynomials $G_U(2t,t)=G_V(2t,t)$. Then
\[
 L_n=X(X-2)\,\mathbb Z[X]_{\le r-2},
\]
where the right side is zero for $r<2$. The same equality holds if the diagonal condition is weakened to equal Hamiltonian counts.

Every packing uses at least three vertices per cycle, so the difference has degree at most $r$. Its value at zero vanishes because both empty packings contribute one. Its value at two vanishes by the odd-cycle formula. Division by the monic factors $X$ and $X-2$ gives the upper inclusion over the integers.

For the lower inclusion let $0\le k\le r-2$. To each endpoint of the shared blue edge, append by ordered join $k$ directed triangles and $n-6-3k$ singleton vertices. A directed cycle lies entirely in one join factor, so $G$ multiplies over the factors. A directed triangle contributes $Y^3+X$ and a singleton contributes $Y$. The new bivariate difference is
\[
 X(X-2Y)(Y^3+X)^kY^{n-6-3k}.
\]
It vanishes identically on $X=2Y$. The score sequences on the two sides still agree, since an ordered join adds the same constant to each old outdegree and appends the same new outdegrees. At $Y=1$ the differences become
\[
 X(X-2)(1+X)^k,\qquad 0\le k\le r-2.
\]
The shifted powers form an integral basis through degree $r-2$ by triangularity with unit diagonal. These actual tournament pairs therefore span the upper bound. The rank is $\max(0,r-1)$. The size-six exchange occurs at the first order where a nonzero difference is possible. The pairs used in the proof have equal count $29\cdot3^k$. A general lattice element is a signed sum of pair differences. Realizing a prescribed positive odd integer as $H(T)$ remains open in general.

## Reproduction and labels

Run `python3 05-knowledge/results/metagraph_interacting_blocks_20261129/triads.py` from the repository root. The script reads every row of the archived [order 4–8 color and node ledgers](../session67_metagraph_enumeration_information_20261026/session67-root/output). For looped cliques it groups vertices by their loop weight, groups edges by their full two-color weights, and enumerates triangles and maximal cliques within each such graph. For mixed triples it intersects mixed-node neighbor sets and reads all six induced entries. At order six it also counts directed cycles directly from the tournament mask.

Session 67 uses an ordered path on $0,\ldots,n-1$, lexicographic bit positions $(i,j)$ with $j\ge i+2$, and a one for a forward arc. To convert to the [October 20 order-six atlas](../merged_metagraph_black_quotient_bridges_20261020/census_n6.json), place the opposite bit at tile $(x,y)=(n-i,n-j)$ and read its merged node in `pi`. The October 20 least mask is the minimum over that entire merged fibre.
