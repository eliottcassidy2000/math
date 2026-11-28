# The numbers 2, 3, 21 and 55 in the Moore ladder

The degree sequence $2,3,7,57$ concerns diameter-two Moore graphs, with the last case conditional. The numerical list $2,3,21,55$ is **not** a single spectral list or the triangular Fibonacci list. In the usual Fibonacci indexing it is $F_3,F_4,F_8,F_{10}$; the positive triangular Fibonacci numbers are $1,3,21,55$, by [Luo Ming](https://fq.math.ca/Scanned/27-2/ming.pdf). In particular 2 is intentionally treated here as a transport number, not a triangular number.

| Degree $d$ | Rooted branch count $d$ | Leaves per branch $d-1$ | Pairs of branches $\binom d2$ | Width outside a fixed pentagon at one site $d-2$ |
|---:|---:|---:|---:|---:|
| 2 | 2 | 1 | 1 | 0 |
| 3 | 3 | 2 | 3 | 1 |
| 7 | 7 | 6 | 21 | 5 |
| 57 | 57 | 56 | 1596 | 55 |

Here a root's neighbors are the branch hubs, and every vertex at distance two has its unique hub. Every two distinct branches are joined by a perfect matching on leaves. The number 2 therefore appears twice before getting to Hoffman–Singleton: it is the degree of the pentagon, and the sheet count in Petersen. Its third occurrence below is a less immediate one. The two right columns describe different interfaces: following the branch-pair pattern from 7 to 57 gives 1596, not 55.

The 21 at degree 7 has a second meaning. With $d=r(r+1)+1$, the two nonconstant eigenvalues are $r$ and $-r-1$. The multiplicity of the negative eigenvalue is $(d+d^2r)/(2r+1)$ by order and trace. Equality with $\binom d2$ reduces to $d=2r+3$ and then $r^2-r-2=0$, so among the positive integral-$r$ cases the agreement occurs **only at degree 7**. This explains why 21 can be counted both by the branch pairs and by an eigenmultiplicity in Hoffman–Singleton, but doesn't identify the eigenvectors with those pairs, nor explain the tournament gap at 21. The width 55, on the other hand, really is $57-2$: it comes from deleting the two on-pentagon neighbors. It also equals the number of alternatives to a specified leaf in the 56-sheet branch transport, as used in the [branch-ring Fibonacci schedule calculation](../moore57_fibonacci_triangular_branch_cycles_20261128/README.md).

## The exact five-branch closure budget

The branch ledger sharpens for a path through exactly four distinct hubs. Fix their order $a,b,c,d'$ and each starting leaf in $a$. Follow three matching edges to an ending leaf in $d'$. These endpoints are not adjacent (otherwise there is a four-cycle). They have a unique common neighbor, necessarily a leaf: separate branches share no hub. It cannot lie in $b$ or $c$. For example, if it lies in $b$, uniqueness of the $a$–$b$ matching forces it to be the leaf already used there, and the other adjacency makes a triangle on the last three leaves. The argument for $c$ is the reverse. Thus each sheet closes through one of precisely $d-4$ fresh branches. If $f_i$ is the number of fixed sheets of the resulting five-matching permutation using fresh branch $i$, then
$$
\sum_i f_i=d-1.
$$
This is a partition of the sheets, not just a numeric upper bound. Three- and four-branch no-detour rings have no fixed sheets by girth. A pentagon entirely among the distance-two leaves must use five distinct branches: two of its distinct vertices in the same branch would be at distance at most two on it, impossible because their unique two-edge route goes through their hub. Summing the ledger over ordered four-hub paths therefore counts exactly $(d)_4(d-1)/10$ pentagons entirely among the leaves, each counted at five starting sites and in two directions.

- **Hoffman–Singleton:** Each ordered four-hub path has three fresh branches sharing six sheets. The root stabilizer acts as the full symmetric group on the seven hubs ([Hafner, stabilizer lemma](https://www.math.auckland.ac.nz/~hafner/his.pdf)), so the three choices have identical counts. The profile is always $(2,2,2)$. The replay verifies this at all 50 roots and gives 504 pentagons entirely among the leaves of each root.
- **Degree 57, conditional:** Each path would have 53 fresh branches sharing 56 sheets. A constant profile is impossible. At least 25 choices have at most one fixed sheet, at most two choices have at least 21, and no choice can have 55: a permutation of 56 sheets cannot move just one. Nevertheless 55 is still the number of *different* sheet choices at a detour. The number of leaf pentagons at each root would be exactly 53,089,344.

The useful parallel is thus a switch from a uniform 6-sheet partition into three doubletons to a necessarily nonuniform 56-sheet partition. In the construction one may enforce this entire partition for a four-branch path at once, including that a starting sheet cannot be claimed by two different inserted branches. It does not assume the high symmetry of the small Moore graphs.

Replay: `node replay.js` checks all ordered four-branch paths in the standard Hoffman–Singleton model and the arithmetic of the larger ledger.
