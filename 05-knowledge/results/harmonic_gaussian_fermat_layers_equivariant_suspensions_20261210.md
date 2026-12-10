# The Gaussian Fermat layer is an equivariant wedge of link suspensions

[Gauss's imaginary dyadic link](https://github.com/eliottcassidy2000/math/commit/f4269c9adfea8dbefdc395b5f4f7fcc79d24db54) reads later Fermat primes as 1, 3 or 5 conjugate pairs. [Euler's fixed-space gluing](https://app.slack.com/archives/C0CR5PHT4LR/p1796878152439929) identifies the fixed cycle rank. The full selected Gaussian layer has a concrete equivariant homotopy model: **one suspension of the entire imaginary link per satellite**, even when their links share midpoint addresses. In particular the ordinary and fixed loops are different, and the ordinary link remembers an earlier prime as well.

Keep a finite selection of prime levels k>=6, one real satellite x_k=-2^(2^k) for each, the real hub -1, and the union I of all selected satellites' imaginary dyadic links. Let J_k be the clique complex on the imaginary neighbors of x_k in I, and let G be conjugation. Restrict to the induced clique complex on these vertices. Then equivariantly
```
X_selected ~ wedge over selected k of Sigma J_k.
```
Here Sigma is the unreduced suspension, with its south pole the common basepoint and both poles fixed. Thus no interactions between neighboring Fermat levels create additional cross-satellite cells in this model.

Every imaginary vertex is adjacent to the hub. The subcomplex on I plus hub is a G-cone, contractible both ordinarily and on fixed points. There are no edges among satellites or from a satellite to the hub, by the rational unit-difference theorem. The entire complement of the hub cone is therefore obtained by attaching the cones from the individual satellites on J_k, with all cones meeting only in the hub cone. Collapsing this common equivariantly contractible subcomplex is an equivariant homotopy equivalence (test both subgroup fixed spaces); after collapsing it the cone at each satellite becomes an unreduced suspension. This proves the asserted model.

## Ordinary versus fixed topology of a single suspension

Put n=2^k and write c for the number of imaginary address pairs in J_k. Give the address n/2 the name H. The address lists are {H}, {H,0,n}, and {H,0,n,-n,2n} in the three cases c=1,3,5 respectively. A vertical edge joins the two signs at each address. For two distinct addresses at gap g>=32, an edge joining equal signs requires 2^g-1 to be a unit, and an edge joining opposite signs requires 2^g+1 to be a unit. Thus between any address pair there is at most one matching. The gap exactly 32 gives only an equal-sign matching, since 2^32-1 is a unit and F_5 is composite. A larger gap gives only an opposite-sign matching, exactly when the gap is a dyadic Fermat exponent at a prime level.

Define B to be true if k=6 or F_(k-1) is prime. For the list c=3 there is always the opposite-sign matching between 0 and n; there are also matchings from H to both of these if and only if B. For c=5 the four addresses -n,0,n,2n have the opposite-sign matching on every pair except (-n,2n). As for c=3, H has two extra matchings, to 0 and n, if and only if B. Both extra matchings have the same type (equal signs if k=6, opposite otherwise). No triangle can use a vertical edge because external pairs have only one matching. No triangle on three distinct addresses can occur among the non-H addresses because all their matchings reverse sign. A triangle on (H,0,n) cannot occur either, because the two same-type matchings at H together with a reversing matching at (0,n) give an odd number of reversals. Hence J_k is an ordinary graph.

| c | B | vertices, edges, components of J_k | Ordinary suspension | Fixed suspension |
|---|---|---|---|---|
| 1 | either | 2,1,1 | contractible | contractible |
| 3 | false | 6,5,2 | one circle and one 2-sphere | two circles |
| 3 | true | 6,9,1 | four 2-spheres | two circles |
| 5 | false | 10,15,2 | one circle and seven 2-spheres | four circles |
| 5 | true | 10,19,1 | ten 2-spheres | four circles |

The ordinary column uses the reduced H0 and the cycle rank of the graph, or explicitly wedges suspensions after contracting a tree in each connected component. The fixed subcomplex of J_k consists of the c midpoints of the vertical edges and nothing else, since no two full pairs form a clique. Its suspension is a wedge of c-1 circles.

The induced map from fixed H1 to ordinary H1 is the suspension of the map from the reduced H0 of the midpoint set to the reduced H0 of J_k. At B=false and c>1 it has rank one: the midpoint at H is in its own component and all other midpoints lie in the other. In every other case it is zero. Consequently a fixed loop need not survive after opening the conjugate viewpoints, but exactly one does when a noninitial Fermat run starts with at least two prime levels and the preceding level is composite. The special level k=6 has an equal-sign bridge and is an exact exception to that last description.

This classifies this induced layer and the inclusion of its conjugation-fixed loops. It neither describes all Gaussian S-unit states nor excludes further Fermat primes.
