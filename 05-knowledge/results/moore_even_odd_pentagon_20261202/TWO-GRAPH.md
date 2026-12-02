# A two-graph codegree criterion for Moore degree 57

**PROVED equivalence.** On 3,250 labelled vertices the following existence statements are equivalent.

1. There is a degree-57 diameter-two Moore graph.
2. There is a two-graph in which every pair belongs to either 112 or 3,136 triples. A two-graph is a set of unordered triples meeting every four-set in an even number of triples.
3. There are two tournaments on the same vertices whose skew sign matrices have entrywise product $S$ with $|(S^2)_{ij}|=3024$ for all $i\ne j$.

More precisely, each labelled Moore graph corresponds to **one complementary pair** of such two-graphs. Either member determines the same labelled graph, including its full automorphism group. These criteria leave existence open.

## From edges to triples and back

For a graph $G$ with adjacency $A$, record the triples spanning an odd number of edges. This gives a two-graph $H$, since each edge of a four-set occurs in two of its triples. In a diameter-two Moore graph of degree $d$ on $n=d^2+1$ vertices, adjacent vertices have no common neighbor and nonadjacent vertices have one. Consequently the pair codegrees in $H$ are
$$
    n-2d\quad\text{on edges},\qquad 2d-2\quad\text{on nonedges}.
$$
At degree 57 these are 3,136 and 112 respectively. Complementing $G$ toggles every triple, so the two-graph complement exchanges the two codegrees.

Conversely, any two-graph has a symmetric Seidel representative $S$ with diagonal zero and other entries $\pm1$, where a triple $ijk$ is recorded if $S_{ij}S_{jk}S_{ki}=-1$. Indeed choose a root $r$, set $S_{ri}=1$ for $i\ne r$, and set $S_{ij}=(-1)^{1_{rij\in H}}$ off the root. The four-set identity gives every remaining triple product. Changing the representative for the same $H$ is conjugation by a diagonal sign matrix. For each pair,
$$
 S_{ij}(S^2)_{ij}=3248-2\deg_H(ij).
$$
Thus the two codegrees are equivalent to $|(S^2)_{ij}|=3024$. Any such symmetric $S$ factors as the entrywise product of two skew tournament sign matrices: choose the first tournament freely and multiply its signs entrywise by $S$ to get the second. Switching either tournament at vertices conjugates $S$ by a diagonal sign matrix. Taking the converse of one tournament negates $S$ and complements $H$. The intrinsic object here is the relative triple system; an individual tournament may break its symmetries. [Earlier single-tournament Gram obstruction](../moore57_tournament_observers_20261124/NATIVE-GRAM.md)

Let $B=S^2$, a positive semidefinite row Gram matrix. Its diagonal is 3,249. If the product of its three off-diagonal signs on any triangle were negative, a sign change on those three coordinates could make all three entries $-3024$. The quadratic form on their all-ones vector would then be $3(3249-2\cdot3024)<0$. All triangle sign products are therefore positive. Using the first row signs to switch $S$ gives
$$
               S^2=225I+3024J.
$$
The constant line is the simple top eigenspace of $S^2$, hence is preserved by $S$. Since $225+3250\cdot3024=3135^2$, the row sum of $S$ is $3135$ or $-3135$. Negate $S$ in the latter case, selecting the other member of the complementary pair. Then $A=(J-I-S)/2$ is a symmetric Boolean adjacency matrix of degree $(3249-3135)/2=57$. Expanding $(J-I-2A)^2=225I+3024J$ and using $AJ=57J$ gives $A^2+A=56I+J$. This verifies the Moore conditions entry by entry. The switch producing the positive Gram entries is unique up to an overall sign on the switching vector, which acts trivially. The row-sum choice then fixes the global sign. [Forward Moore Seidel spectrum](../moore_zero_set_centered_pythagorean_20261201/README.md)

## Reconstruction from one rooted link

Fix any vertex $r$. Store just $L_{ij}=1_{rij\in H}$ on the other vertices. Its row sums are the codegrees of $ri$. Exactly one codegree class has size 57 at this root. Those 57 vertices are its neighbors in the recovered graph. If **112** is the codegree of this size-57 class, complement the link off the diagonal; otherwise keep it. Write $L'$ for the resulting link and $b_i$ for membership in the size-57 class. Recover the remaining edges by
$$
                 A_{ij}=L'_{ij}\mathbin{\oplus} b_i\mathbin{\oplus}b_j
                 \qquad (i,j\ne r,\quad i\ne j).
$$
This gives a quadratic-time inverse on valid inputs. The forward and inverse maps commute with relabelling. In particular $\operatorname{Aut}(H)=\operatorname{Aut}(G)$ for either choice of $H$. A partial test on one unverified link can suggest a candidate. Checking its full Moore equation and, when a triple system was supplied, its four-set rule or agreement with the candidate establishes validity.

**FINITE-EXACT controls.** On Hoffman–Singleton the link counts are 36 on the seven neighbors and 12 on the 42 nonneighbors. The inverse recovers the labelled graph from every root and both choices of triple complement. On Petersen both codegrees equal four; the multiplicity decoder fails at precisely this collision among the nontrivial integer Moore degrees. On the pentagon the two levels separate but their valencies both equal two, and the complementary graph is another labelled pentagon. The degree-57 uniqueness argument uses its specific constants.

Run `python3 -B two_graph_check.py` in this directory. The [standard-library replay](two_graph_check.py) also tests an independently switched pair of tournament observers, rejects a single-edge perturbation of the Hoffman–Singleton control, and checks the degree-57 arithmetic.
