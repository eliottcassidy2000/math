# In the 4+24 signature the 24-shore has four named triangle factors

Use the [double-32 permutation reduction](https://github.com/eliottcassidy2000/math/blob/c9aac0085691c276a1c5bf193cf69b7a6f8ad16c/research/moore57-norm120-double32-pinned-permutation-block.md) and keep the [4+24 class signature](https://github.com/eliottcassidy2000/math/blob/ecfc53da4fffe093714765493e2545086c7070e1/research/moore57-norm120-single32-class-component-signatures.md). The other shore has the same component orders 4,24,32. Write R for the cubic deficiency graph on one 24-component and write C for the adjacency on the opposite 32-component with four named fibers of size eight.

The incidence V from the 24-component to the 32-component is four one-hot blocks V_i of size 24×8. Each row has one contact per fiber (pair it with each of the four source tetrahedron vertices); each column has three contacts (after four in the other 32 and one in the tetrahedron). Thus each V_i is a partition of the 24 vertices into eight triples. Its within-part edges form a triangle factor T_i=V_i V_i^T−I. Different factors have no shared edge by absence of incidence 4-cycles. None uses an edge of R, since those vertices have no common incidence neighbor at all. In code terms the 24 vertices are length-four words on eight letters, with maps into each alphabet three-to-one and no two words agreeing in more than one coordinate.

For each i the original intertwined deficiency adjacency now has the named form
```
R V_i = sum_{j≠i} V_j C_ji.
```
This is stronger than a total contact count: at each word and for each coordinate, the three labels read from its R-neighbors must be exactly the multiset of the three labels transported from the other coordinates by the missing-match permutations. Summing a product with the transpose and using the whole intertwiner shows that the union T=T_0+...+T_3 commutes with R.

The 24×24 incidence Y between the two small components is 4-regular, since each vertex there already has four contacts in the opposite large component and none in the tetrahedron. Its Gram is prescribed by the *four actual triple partitions*, not by a free integer matrix:
```
Y Y^T = 3I + J − R − T.
```
At the other shore there is a second independently named quadruple, and the same formula holds for Y^T Y. Equivalently, the 24 blocks of size four on the first shore are a clique decomposition of the 12-regular residual graph with adjacency J−I−R−T. Each pair of vertices not covered by R or a triple factor must occur exactly once, and no other pair can occur. The deficiency graph obtained from these blocks on the opposite side must satisfy its own four triple-factor partitions.

Thus one can search on 24 marked words and a pair of commuting adjacency matrices before choosing any of the nine permutations of the 32×32 block. The projection only gives necessary tests and does not assert a realization; the marked neighbor identities show what an order-only relaxation would miss.
