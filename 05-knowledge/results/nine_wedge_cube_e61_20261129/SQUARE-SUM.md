# What 14 and 15 can select, and where a third additive correction first fits

**PROVED with the finite thresholds certified below.** The square-sum graph on \(1,\ldots,24\) already contains a family of positive integer edge weights with the following property. For every odd \(h\ge15\), two simple paths between the same fixed endpoints have lengths \(h,h+2\) and differ by one detour. Three such corrections coexist on a single cube. The weights depend only on the square root of the endpoint sum. At the prescribed \(E_{61}\) this gives an exact inverse for weighted path **length**. Transferring these lengths to ordinary tournament Hamiltonian path **counts** is a further requirement. The same family reaches both edges incident to the forbidden value 21.

The [five-vertex wedge theorem](../hyperelliptic_kernel_catalan_20261129/WEDGES.md) distinguished a correction to an average from a common set of physical representatives. The [earlier circuit detours](../quintic_pollock_29_20261129/REROUTES.md) fixed representatives for a different, five-bit *circuit* problem at 33. Here paths have two fixed endpoints, and each of the three operations has one fixed circuit as its edge difference everywhere. We inherit the [THM-4510 reflection graph and the fifteen-vertex path](../../../session211/square-sum-port-bridge/sources/THM-4510-sum-graphs-as-reflection-orbits-pythagorean-zigzags.md). The additional datum required for exact length is the number of edges of each root gained and lost.

## An exact inverse from the even–odd cut

Write \(Q_n\) for the simple graph with an edge \(u v\) precisely when \(u+v=r^2\) is a square. In \(Q_{24}\) start with
\[
 7,9,16,20,5,4,12,24,1,8,17,19.
\]
Toggle any subset of the following circuits by symmetric difference of edge sets, with the last vertex understood to connect back to the first.
\[
 A=(1,3,13,12,24),\quad B=(1,8,17,19,6,10,15),\quad
 C=(2,7,9,16,20,5,11,14).
\]
In the base path the three switchable intervals are \(12,24,1\), \(1,8,17,19\) and \(7,9,16,20,5\). Substitution of the complementary arc of each circuit is a simple detour. The three circuit supports are edge-disjoint. Only the first two meet at a vertex, their common terminal 1, so these substitutions work in all eight combinations. The changes in the counts of the five square-root labels are as follows.

| Object | Root 2 | Root 3 | Root 4 | Root 5 | Root 6 |
|---|---:|---:|---:|---:|---:|
| Base path | 0 | 2 | 2 | 4 | 3 |
| Toggle \(A\) | 1 | 0 | 1 | 0 | −1 |
| Toggle \(B\) | 0 | −1 | 2 | 1 | −1 |
| Toggle \(C\) | 0 | 1 | 1 | −1 | −1 |

The rows for the toggles are linearly independent modulo two. More importantly their changes in the **integer** sum of the root-3 and root-5 columns are all zero. These are exactly the edges crossing the even–odd cut. Every corner crosses it six times. Give the five roots the positive costs
\[
                 (1,\ 2+k,\ 2,\ 1+k,\ 1),\qquad k\in\mathbf Z_{\ge0}.
\]
The base has cost \(15+6k\). The dot product of each change row with the weights equals two. Thus all eight costs are \(15+6k+2|S|\). In particular choose \(k=\lfloor(h-15)/6\rfloor\) and a corner with \(|S|=((h-15)\bmod6)/2\). At least one forward toggle remains and gives cost \(h+2\). If integer edge lengths are desired as ordinary path lengths, subdivide each edge into the indicated positive number of unit edges.

For any odd \(p\ge3\), \(E_p=2^{p-1}(2^p-1)\equiv4\pmod6\), even without assuming \(2^p-1\) prime. Taking \(k=(E_p-16)/6\) puts \(E_p-1\) at the bottom of the cube. At exponent 61 the common shift is \(k=443075998594971957442448769325640360\). At \(k=0\) the top is 21, and at \(k=1\) the bottom is 21. Consequently a single map from the whole family to tournaments preserving absolute cost as the Hamiltonian count cannot exist.

## A general locality theorem for ordinary path length

Consider a simple graph with strictly positive real edge weights. Take an affine cube of edge sets \(P_S=P\triangle\bigtriangleup_{i\in S} C_i\) in which every corner is a simple path from the same \(s\) to the same \(t\). Each \(C_i\) is a simple circuit. Require each cube edge to be a **single detour**: the circuit and the current path intersect in exactly one nonempty path, including all common vertices. This allows replacing the old arc by the complementary arc without a second reconnection.

**PROVED.** On each two-dimensional face, the absolute mixed difference of length equals twice the total weight of the common edges of its two controls. In particular, the weighted length on a physical cube is an affine function of its bits if and only if its distinct circuit controls are pairwise edge-disjoint.

For controls \(A,B\), a common edge with weight \(w\) contributes \(+2w\) to \(L(P\triangle A\triangle B)-L(P\triangle A)-L(P\triangle B)+L(P)\) if originally used, and \(-2w\) if originally unused. The one-detour condition forces all common edges to have the same sign. To see this, assume there is a common edge in \(P\), and let \(U,V\) be the old detour intervals along \(P\). They overlap in at least one edge. If \(U\subseteq V\), replace \(U\) by its new arc \(U'\). The resulting intersection with \(B\) still contains both endpoints of \(V\). Connectedness would force the entire \(U'\) into \(B\). If containment is proper, at least one endpoint of \(U\) is internal to \(V\), where the two incident edges of \(B\) are already on \(V\), a contradiction. If \(U=V\), this would give identical circuits. Exchanging the two controls treats the opposite containment.

The endpoints therefore strictly interleave. In the order \(a<c<b<d\), write \(U=[a,b]\), \(V=[c,d]\). Replacing \(U\) leaves the subinterval \([b,d]\) in the intersection with \(B\). If the new arcs of the two controls shared an edge, connectedness would require the edge of \(U'\) entering \(b\) also to belong to \(B\). This is impossible because \(b\) is internal to \(V\). Hence there is no shared edge outside \(P\). This proves the signed interaction formula. Applying it to the two-faces proves necessity in every dimension. For edge-disjoint controls, independent edge contributions prove sufficiency directly.

The root-signature space alone cannot see this obstruction. It retains the parity of the number of edges of each root. It forgets which physical intervals supply them, and which of their edges are added or removed.

## The 14-to-15 paths acquire one, two, three choices

At \(n=14\) the graph is a tree. Adding 15 joins 1 and 10 by the new path \(1,15,10\), closing the first circuit and enabling the known spanning chain. For the two *fixed endpoints* 14 and 15, the first one-, two- and three-dimensional cubes with independent root signatures and a single detour per bit occur at **15, 19 and 20**.

At 19 the graph has a theta between 1 and 6. Its three branches are \(1,3,6\), \(1,15,10,6\), and \(1,8,17,19,6\). A path from 15 to the exit at 3 has four choices. The doubled-up directions of its physical square are the two circuits that contain the full third branch. At 20 the bridge \(3,13,12,4,5\) leads to a further two choices from 5 to 14 around the eight-cycle \((2,7,9,16,20,5,11,14)\). The leaf 18 cannot occur internally. These are exactly the eight simple paths with endpoints 14 and 15. The graph cycle ranks before 15, at 15–18, and at 19 are respectively zero, one and two, giving the lower bounds even if endpoints are free. Taking opposite arcs around the third branch and then around the eight-cycle gives the three independent root increments \(\{2,6\},\{3,5,6\},\{3,4,5,6\}\).

From the shortest length-eight path, let \(x,y\) toggle the two theta circuits (the six-cycle then the seven-cycle), and let \(z\) toggle the eight-cycle. The actual path length is
\[
                      8+4x+5y-8xy+4z .
\]
Both theta circuits contain the four-edge third branch, which is absent at the bottom. Its two occurrences in the mixed difference give exactly \(-8\). In particular no strictly positive reweighting of the edges makes these three physical controls additive. This explains why the independent signatures at 20 need a different graph for exact corrections.

## Below 25 and the first unweighted physical cubes

**FINITE-EXACT.** Count each undirected circuit once, retaining its edge-root parities for roots 2 through 6. These parities are independent when their vectors are independent over \(\mathbf F_2\).

| Order | Lengths of every independent edge-disjoint circuit triple | Vertex-disjoint circuit triples | Of these, triples with independent masks |
|---:|---|---:|---:|
| 23 | none | 0 | 0 |
| 24 | \((5,7,8)\) | 0 | 0 |
| 25 | \((5,7,8)\) | 1 | 0 |
| 26 | \((5,7,8),(6,8,8),(6,8,8)\) | 3 | 1 |

The first triple in the table gives the three controls of the weighted construction. Their two odd lengths force odd unweighted gains, since toggling a circuit \(C\) changes length by \(|C|-2|P\cap C|\). Thus 24 is the first order where positive weights can support a physical additive three-cube with independent masks. At order 25 the unique triple of vertex-disjoint cycles has one circuit with zero signature. At neither order can three independent *unweighted* even gains fit together physically. The locality theorem makes the edge-disjointness test necessary.

For arbitrary endpoints the first three-dimensional cube of fixed circuit toggles, all with unweighted gain two, appears at **25** if each difference need only be a simple circuit and at **26** if every change must be a single detour. The eight corners in both cases are simple paths, all with the same endpoints and three independent root-signature increments. At 25 the relaxed witness starts at the path \((1,3,6,10,15,21,4,12,13,23,2,7,9)\). Toggle the circuits
\[
 (1,3,6,19,17,8),\quad (2,14,11,25,24,12,13,23),\quad
 (2,7,9,16,20,5,11,25,24,12,13,23).
\]
The last two share edges whose positive and negative length contributions cancel. Replacing them involves multiple pieces on some transitions.

At 26 take \((1,3,6,10,15,21,4,5,11,14,2)\) with the three vertex-disjoint circuits
\[
 (1,3,6,19,17,8),\quad (4,12,13,23,26,10,15,21),\quad
 (2,7,9,16,20,5,11,14).
\]
The selected shorter arcs have lengths 2, 3 and 3, and their complementary arcs have lengths 4, 5 and 5. The physical length cube follows at once.

For the prescribed endpoints **14 and 15**, the first physical gain-two length cube is at **33**. At that order there are exactly 62, counted by their lower path and unordered set of three controls. Their base lengths \(11,12,13,14,15,16,17\) have respective multiplicities \(5,9,9,13,18,6,2\). All 62 have edge-disjoint controls as required by the theorem; exactly 42 have vertex-disjoint controls. In every one the new square edge \(31\! -\!33\) occurs in a control, so it must change along at least one direction. This very edge also had to change in the prior [first coherent five-dimensional section for circuit masks at 33](../quintic_pollock_29_20261129/REROUTES.md).

One witness has the base path
\[
 (14,2,7,9,16,20,5,4,12,13,3,1,8,28,21,15).
\]
Its controls are \((7,9,16,33,31,18)\), \((4,5,11,25,24,12)\) and \((6,10,15,21,28,8,17,19)\). The resulting lengths are 15, 17, 19 and 21. In all these statements the direction controls are fixed in advance. Other notions of a cube with different physical circuits on parallel edges are outside this enumeration.

**Reproduction.** Run `python3 square_sum_cubes.py` from this directory. The script enumerates simple paths from each starting vertex and simple circuits by their least vertex and ordered pair of neighbors. A path is stored by its edge set. For a lower path of length \(h\), try upper neighbors of length \(h+2\) whose symmetric differences are simple circuits with nonzero signatures. Keep pairs giving a corner of length \(h+4\), and triples giving a corner of length \(h+6\) with independent signatures. In the physical search each of the twelve edge moves is also tested. The intersection of a path and a circuit is a linear forest, and has exactly one nonempty component including *all* common vertices precisely when the common edges are nonempty and their number is one less than that of the common vertices. The negative tests at 24, 25 and 32 suffice for all smaller orders by monotonicity of the graph and markings. [Enumeration and certificate](square_sum_cubes.py)

## How much compression would a tournament transfer require?

**PROVED using Busch's strong minimum and the permanent bound.** If a tournament and its one-arc reversal have ordinary Hamiltonian path counts \(E_{61}-1,E_{61}+1\), both can be restricted to the same set of **39 to 157 vertices**, preserving both counts and the physical flip. At least one restriction is strong. Thus the subdivision used to turn the large square-sum weight into ordinary path length cannot be read as one active tournament vertex per unit of length.

The strong components of a tournament form a total order, and its Hamiltonian path count is the product of their counts. If the reversed arc lies in a strong component, retain that component. If it goes from one component to a later one, retain the closed interval between them. In the latter case reversing the arc makes the retained interval strong unless the two components are consecutive singletons, in which case the counts were equal. To see the assertion, vertices in a component reach one another without the distinguished arc. If either endpoint component has more than one vertex or there is an intermediate component, an alternative forward route between the distinguished vertices survives. The reversed arc then gives a return path from the last component to the first; every intermediate component has both a forward entrance and exit. All exterior components in both cases contribute a factor dividing the two target counts. Their gcd is one. A nontrivial strong component has at least three Hamiltonian paths, whence each exterior component is a singleton.

For the upper bound Busch's sharp minimum gives \(f(157)=5^{52}\) and \(f(158)=9\cdot5^{51}>E_{61}+1\). Its successive values are increasing. For the lower bound it suffices to exclude tournaments of order 38: smaller ones can be padded with transitive terminal vertices preserving the count. Adjoin one bidirected vertex to an arbitrary 38-site tournament. Each Hamiltonian path closes to a unique Hamiltonian cycle in the new digraph, counted once by starting at that vertex. Its adjacency permanent counts all directed cycle covers, giving an upper bound on the path count. The new row has sum 38. The original rows have sums \(1+\deg^+(i)\) averaging \(19.5\). Brégman's permanent inequality gives the product of \((r!)^{1/r}\) over the row sums \(r\). The sequence \(\log(r!)/r\) is concave in this finite range (the exact integer inequalities are in the script). Therefore the product is largest for nineteen rows of sum 19 and nineteen of sum 20. The bound becomes
\[
               (38!)^{1/38}\,19!\,(20!)^{19/20}<E_{61}-1 ,
\]
as verified by raising both sides to the power 380. This gives the stated interval without assuming anything about the arc location, receiver, or construction. [Busch's theorem](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) · [Brégman's inequality, Radhakrishnan's proof](https://doi.org/10.1006/JCTA.1996.2727) · [Alon's tournament permanent method](https://web.math.princeton.edu/~nalon/PDFS/hamilton.pdf) · [THM-4744, exact strong minimum and interval chains](../../../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md)
