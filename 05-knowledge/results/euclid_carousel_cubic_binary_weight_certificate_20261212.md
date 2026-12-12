# A cubic two-weight certificate for the carousel converse

The [weighted carousel polynomial](https://github.com/eliottcassidy2000/math/commit/ba3ef8650f58c02dda75e04ad43d6132aeec029e) is unchanged by reversing the skeleton at every positive child-size vector. The [four-vertex converse](https://app.slack.com/archives/C0CR5PHT4LR/p1797034022573999) shows that no other skeleton has this property. The converse can be tested more cheaply: for regular skeletons, the first two weighted Laplacian moments never distinguish the directions, but **one cubic moment with child sizes only 1 and 2 always does** if the skeleton is not a carousel. In fact only three children need doubling, and the same three-child test works for the **full unweighted tournament blowup by transitive children**. Compare the [independent quotient three-slot proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797034067166329).

## The weighted-quotient moment

For a weight vector w, write d_i and d'_i for the weighted outgoing and incoming sums at vertex i. In a tournament the weighted outgoing Laplacian has
```
tr L = Σ d_i,
tr L² = Σ d_i²,
tr L³ = Σ d_i³ − 3 Σ_(cyclic triangles ijk) w_i w_j w_k.
```
There are no oriented 2-cycles. The triangle term in the cubic trace is unchanged by reversal. In a regular tournament Σ(d_i−d'_i)=0 for every w. Moreover d_i+d'_i=N−w_i and Σ w_i(d_i−d'_i)=0 by exchanging the two endpoints of every arc. Therefore the first and second moment differences vanish identically for every weight vector in the regular case.

A regular noncarousel has an induced four-vertex set U consisting of a directed triangle and either its source or its sink. Indeed if neither occurs, each in- and out-neighborhood is transitive. Order both neighborhoods of one vertex transitively; regularity forces the cross matrix to have row sums i and column sums r−j+1 where r=(n−1)/2. Those sums force the carousel's staircase by peeling its full column and now empty shortest row.

Take the source case, with the sink case reversing signs, and let a_i,b_i be the outgoing and incoming sums for w=1_U. Inside U the respective lists are (3,1,1,1) and (0,2,2,2). Their cubic difference is 6, with equal first and second moments. Outside U, a_i+b_i=4. Write x for the number of outside vertices of a_i=4 minus the number of a_i=0, and y for the corresponding imbalance 3 versus 1. Regularity gives 4x+2y=0, because the inside trace already agrees. The outside cubic difference is consequently 64x+26y=12x. The full quotient difference is 6+12x, nonzero modulo 12.

Now add weight 1 at every vertex. Since the skeleton is regular, every weighted degree simply gains r under either orientation. Expanding cubes, the two lower moment differences vanish, so the cubic difference remains exactly 6+12x. Thus doubling precisely the four marked children, with all other sizes 1, suffices. More generally w=1+v·1_U scales the difference by v³. For nonregular skeletons just double one vertex of unequal unweighted in- and outdegree; a weighted trace difference already suffices.

## Three doubled slots, on the quotient and on the full tournament

The cubic difference is a homogeneous polynomial in the weights. Its coefficients on w_j³ vanish by regularity. Its coefficients on w_j²w_k also vanish, because every pair has equally many common predecessors and common successors: if j→k, the count of common successors minus common predecessors equals outdegree(k) minus indegree(j), by canceling the same intermediate vertices k→v→j. It follows that only squarefree triple terms can occur, with coefficient 6 times common-predecessor minus common-successor imbalance.

The nonzero four-slot result is the sum of its four triple coefficients. Therefore at least one triple already has nonzero cubic difference. Uniform shift invariance then lets us put size 2 on precisely that triple and size 1 elsewhere. This argument proves the triple criterion without an inverse matrix.

For the actual unweighted blowup by transitive children, the quotient is only one part of the polynomial. But a two-vertex child at i contributes just one additional eigenvalue d_i+1. On the three doubled vertices, d_i=r+a_i where the a_i are the unweighted outdegrees *inside the chosen triple*. The converse has the list r+b_i. Every three-vertex tournament is self-converse, so these two lists coincide as multisets. The contributions of the extra eigenvalues agree at every moment, not just the cubic one. Thus the same three doublings distinguish the full unweighted Laplacian at cubic order. One or two doublings cannot distinguish through degree three in the regular case, by the squarefree quotient formula and the same observation on the extra eigenvalues.

As a finite cross-check, exact enumeration at order 9 found 3,230,080 labeled regular tournaments; exactly 40,320 pass equality of the common-in and common-out counts on every triple, all locally transitive (precisely the carousels). The modular proof gives the criterion at every order, without relying on that census.
