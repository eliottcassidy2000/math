# Integral reflection gluing of the 45 CRT coordinates

Combine the [rational 23+22 sign split and Petersen control](https://github.com/eliottcassidy2000/math/blob/f1713bac477c7dad13cd60f792d4a5b023b74958/research/gilbreath-wheel-width45-sign-sectors-petersen-control.md) with the [raw arc Smith data](https://github.com/eliottcassidy2000/math/blob/0483a669ef220c9d5f58e07cc803c271f0ec0faa/research/gilbreath-width45-integral-smith-and-marked-sign-contrast.md). The new calculation is the **coordinate lattice itself**, before applying the raw arc map. It computes what the parity splitting necessarily fails to recover integrally.

For an odd prime p, let Λ_p be the integral zero-sum lattice on its p−1 units and let R negate the labels. Choose one antipodal pair {+0,−0} as origin, and orient each other antipodal pair {+i,−i}. An integral basis consists of
```
e_(+i)−e_(+0), e_(−i)−e_(−0)  (i≠0), and e_(+0)−e_(−0).
```
R swaps the two vectors in each ordinary pair and negates the last one. Hence Λ_p is a direct sum over Z of (p−3)/2 swap blocks and one sign line.

For a block of s primes with total rank d=∏(p−2), take the tensor product of these bases. Two swap blocks tensor to two swap blocks; a swap block tensored with a sign line is isomorphic to a swap after changing the sign of one basis vector; the product of all last lines is a single line with sign (−1)^s. Thus the simultaneous reflection module is integrally
```
 (d−1)/2 ordinary swap blocks, plus one line of sign (−1)^s.
```
In each swap block the sum and difference of the two coordinates span an index-two sublattice (the two recovered entries must have the same parity). Hence the quotient by the sum of the integral even and odd lattices is **(Z/2)^((d−1)/2)**, with no higher powers or odd torsion. Over a ring where 2 is a unit the two sectors are a genuine direct sum.

At the actual right block (7,11) this is **22 separate order-two gluing bits** alongside 23 even and 22 odd ranks. On the 45 named Petersen switches, an involution of the six underlying symbols permutes the edges. The [Petersen control](https://github.com/eliottcassidy2000/math/blob/f1713bac477c7dad13cd60f792d4a5b023b74958/research/gilbreath-wheel-width45-sign-sectors-petersen-control.md) gives 20 disjoint exchanges for the highlighted torsion involution and 18 for the other nontrivial types. Their corresponding integral parity-gluing quotients are **(Z/2)^20** and **(Z/2)^18**, respectively. These cannot identify the lattice with its 22 exchange blocks. This dyadic sector defect is a *different quotient* from the raw arc Smith defect, which has higher two-adic lengths and also odd-primary lengths.

This sign decomposition is independent of a collision law, prime counts, or Ogg's classification. It supplies a finite marked gluing test: where the signs are finally recombined, the same 22 binary compatibility conditions must be retained, not just separate dimensions over Q. The signed 3/4 rail likewise requires compatible signs, although its two Boolean supports are a different object and not the 22-dimensional parity ledger.
