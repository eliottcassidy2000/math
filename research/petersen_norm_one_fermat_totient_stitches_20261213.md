# Norm-one Hamilton stitches and the Fermat coprimality count

Extends the [fivefold torsion/cycle card](https://github.com/eliottcassidy2000/abstract-structures/commit/af0eea3377735d3b818aa88fdce12a70938a027b) and the [physical-pentagon stitch count](https://github.com/eliottcassidy2000/math/commit/c0cd9ade6b5c4e9394c11f23434ecfc3957f7716). The two quotients being used are different.

Let q be a power of two, q≥4. View K=F_(q²) as a two-dimensional F_q-space. Join nonzero vectors by determinant one (physical edges) or when their ratio lies in F_q* (scalar edges). For q=4 this is the completed Petersen line graph. At larger q this uses entire scalar cliques, not the three-element scalar packets of the Erdős #600 determinant hosts. Let g generate the norm-one group of order m=q+1.

Every x∈K* has a unique representation a g^j, a∈F_q*: the two subgroups have coprime orders and their orders multiply to q²−1. The quotient by g has n=q−1 vertices, the scalar levels a. A scalar edge between different quotient levels has shift zero. A physical edge from a g^j to b g^(j+d) exists exactly when
```
a b det(1,g^d)=1.
```
Indeed g^j has determinant its norm, one. For d≠0 the determinant det(1,g^d) is nonzero since no other norm-one element belongs to F_q*.

A Hamilton circuit invariant under g projects to a Hamilton circuit of the n scalar levels: the order-m group acts on the circuit as a rotation (m odd), and its vertex orbits are exactly those levels. Conversely lift a quotient circuit by choosing one shift on each edge. The lifted graph is one Hamilton circuit iff the total shift is a unit modulo m; in general it has gcd(m,total shift) cycles of equal length. This is the regular cyclic-lift calculation, keeping the shifts rather than only the quotient.

**Exact one-physical count.** Consider lifts with exactly one physical edge in the quotient, i.e. m physical edges on the full circuit. Fix a nonzero unit d modulo m. Among n scalar levels, the equation ab=det(1,g^d)^(-1) has (q−2)/2 unordered solutions with a≠b: the squaring bijection gives exactly one excluded fixed level. Each unordered pair belongs to (q−3)! undirected Hamilton circuits of K_n. For each such circuit choose a canonical orientation; then d specifies the shift in that orientation and the remaining links are scalar. No factor of two is needed because orientation was fixed once per undirected quotient circuit. This gives exactly
```
(q−3)! (q−2) φ(q+1) / 2
```
invariant circuits with this prescription. At q=4 the answer is four, the previously checked ten-scalar-edge half of the eight symmetric cycles. No other type is counted by this formula.

The proportion of shifts closing into one tour is φ(q+1)/q. It is one iff q+1 is prime, and strictly between zero and one whenever q+1 is composite. Therefore the cycle test does distinguish the Fermat primality cases when all shifts are read, but it is an exact repackaging of the totient test, not an obstruction that forbids another Fermat prime. The ordinary norm-one clock still has length q+1 in both cases.
