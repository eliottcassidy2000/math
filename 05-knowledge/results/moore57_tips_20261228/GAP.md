# A gap of twelve in the internal hexagon count

**PROVED.** Every girth-at-least-six cubic cover $D$ of $K_4$ with 56 vertices per class has either 336 simple hexagons or at most 324. Both bounds are attained **for the cubic cover alone**. In the case of 336 hexagons, the cover consists of fourteen identical four-sheet components, with the explicit matchings below.

Thus in the [exterior walk test](WALKS.md) the observable $\sum_x q_x$ is **either zero or at least 72**. At zero all 2,968 rows have $q_x=0$, and the four marked branches have a common cyclic internal coordinate. For any exterior with all edge codegrees at most 57, a value strictly between zero and 72 forces a restricted star by the [local criterion](../moore57_lines_20261228/STARS.md). The gap uses the actual sheet count.

## Triangular transports

Orient the faces of a tetrahedron on classes $0,1,2,3$ so that each edge is traversed in opposite directions on its two faces. A face is indexed by its omitted class. Write $P_i$ for the permutation obtained by following face $i$ from any one of its classes, specifying that starting class whenever needed. Changing the starting class conjugates the permutation. It has no fixed points by girth. Denote its number of transpositions in disjoint cycle form by $t_i$.

For faces $i,j$ take the same starting class at one end of their common edge and let $d_{ij}$ count the input sheets on which their returns differ. Starting at the other end conjugates both by the same matching, so $d_{ij}$ is well-defined. Every three faces have a common starting class. Consequently the $d_{ij}$ satisfy all triangle inequalities, and equality at distance zero defines a partition of the four faces. Positive distances are at least two.

Each projected hexagon has either three or four colors, with each color repeated at most twice. A three-color hexagon follows one face twice, accounting for $t_i$. A four-color hexagon repeats two colors at opposite positions, giving a cyclic word $vwa vwb$ after rotation or reversal. The repeated colors are $v,w$, the common edge of the two faces. Follow the face starting $v\to w\to a$ and then the inverse of the other face. The lift closes precisely when the two oriented returns agree on its initial sheet. This counts each such hexagon once since fixing $v,w,a$ in this order fixes a unique starting position and direction. Every closing lift is simple by girth. Thus with $h_6$ the number of hexagons,
$$
                 336-h_6=\sum_{i<j}d_{ij}-\sum_i t_i.               \tag{1}
$$

No $P_i(x)$ equals $P_j^{-1}(x)$. Indeed the two paths would use the common edge both first or both last, leaving a quadrilateral on the two distinct other colors. Thus each transposition of $P_i$ forces disagreement on both of its sheets with every $P_j$. In particular
$$
 d_{ij}\ge 2\max(t_i,t_j),\qquad
 \sum_{i<j}d_{ij}\ge3\sum_i t_i.                                    \tag{2}
$$
Moreover $t_i>0$ forces **all** three incident distances to be at least four. If $P_i$ swaps $x,y$, the map $P_j$ must send both outside $\{x,y\}$ by disagreement and absence of fixed points. The two preimages under $P_j$ of $x,y$ are further distinct disagreements.

## The zero-distance partition

Label slots so the three matchings out of class 0 are identities. Write $A,B,C$ for the remaining matchings $1\to2$, $2\to3$, $3\to1$. Use the oriented faces $012,023,031,132$. At class 0 the first three return permutations are $A,B,C$. At class 1 the returns of the first and third faces are still $A,C$, and the last face has return $F=A^{-1}B^{-1}C^{-1}$, composing from right to left.

* **Four equal.** Then $A=B=C$ and $A=A^{-3}$. There are no fixed points or transpositions. Thus $A$ consists of fourteen 4-cycles, giving the asserted components and $h_6=336$.
* **Three equal.** Relabel to have $A=B=C$. Reversing all face orientations if needed preserves distances. Each positive distance is $d=|\operatorname{supp}(A^4)|$, a positive multiple of four because all unaffected cycles have length four. The permutation $A$ has neither fixed points nor transpositions, and a 3-cycle would give a fixed point of $F=A^{-3}$. Thus $d\ge8$. The right side of (1) is at least $3d-d/2\ge20$.
* **Two pairs.** Relabel to have $A=B$ and $C=F$. There are no transpositions and the four nonzero distances equal $d=d(A,C)$, where $d(\cdot,\cdot)$ denotes Hamming distance. Here $C^2=A^{-2}$. If $d\le2$, then $|\operatorname{supp}(A^4)|=d(A^2,C^2)\le4$. This support is a multiple of four and cannot equal four, since the affected cycles have lengths other than one, two and four. Hence $A^4=I$. Now $C=A\tau$ for a transposition $\tau$. Since $C^2=A^2$, the pair swapped by $\tau$ would be invariant under $A$, impossible. So the deficit is at least twelve.
* **One pair.** Write $A=B$ and use the positive distances $d=d(A,C)$, $e=d(A,F)$, $f=d(C,F)$. Their weighted sum is $2d+2e+f$. If a transposition occurs, at least three of the five positive distances are at least four and the transpositions belong only to singleton faces. With one such face the sum is at least 16 and only its incident distance $f$ can contribute a subtraction of at most $f/2$ in (1). Thus $2d+2e+f/2\ge14$. With both singleton faces carrying transpositions, all five distances are at least four, and (2) gives deficit at least $40/3$. Otherwise a deficit below twelve requires $d=e=2$ and $f\le3$. Since $F=A^{-2}C^{-1}$, we have $|\operatorname{supp}(A^4)|\le d+e=4$, so again $A^4=I$. Write $C=A\tau$. Both ends of the transposition $\tau$ must lie on different 4-cycles, since splitting a 4-cycle creates a fixed point or two transpositions. But $F=A(A\tau A^{-1})$, so $f$ is the distance between transpositions on disjoint pairs, namely four. This contradicts $f\le3$.
* **Four singletons.** Without transpositions the sum of the six distances is at least twelve. With a transposition at least three distances are at least four, giving a sum of at least 18, so (2) gives deficit at least twelve.

The [checker](check_gap.py) realizes both endpoints, verifies the girth and counts the hexagons directly as well as by (1). It uses one base permutation of cycle type $4^{14}$ and a single transposition between two cycles in one matching. Run `python3 -B check_gap.py | diff -u check_gap.out -`. This verifies the cubic example, without claiming an exterior realizing it.
