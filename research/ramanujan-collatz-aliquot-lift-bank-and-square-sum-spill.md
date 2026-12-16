# Four aliquot lifts for the dyadic–ternary compiler, and a marked square-sum spill

**Proved:** exact coverage by four fixed aliquot cofactors, sharp in that bank model; an opposite obstruction to residue-only aliquot descent; and a square-sum obstruction removed by the negative-cycle shift. None of these extends the percentage of positive Collatz seeds certified by the compiler, or proves convergence of either dynamical system.

## Four guarded heads

The old [guarded aliquot compiler](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/05-knowledge/results/aliquot_guarded_cycles_20261014e.md) fixes a cofactor c, keeps the prime guard on p, and uses s(cp)=s(c)p+sigma(c) when p is prime and p does not divide c. The [20-step Collatz compiler](https://github.com/eliottcassidy2000/math/blob/7e9e85f46b8f4c0056aa4efadc6f99c023496654/research/collatz-lateral-first-hit-joins-dyadic-ternary-compiler.md) starts from a marked integer in a dyadic class, possibly with further ternary restrictions. Compose the two in this order, retaining the map type of every edge.

Every class modulo 2^a*3^b with a,b>=1 contains infinitely many aliquot images from the following four fixed cofactors:

| parity of desired image y | c | y=s(cp) | only excluded y mod 3 for an infinite prime lift |
|---|---:|---:|---:|
| odd | 3 | p+4 | 1 |
| odd | 5 | p+6 | 0 |
| even | 2 | p+3 | 0 |
| even | 36 | 55p+91 | 1 |

Every slope is a unit modulo 6 and the target parity gives an odd prime class; avoiding the last column gives a unit class modulo the entire wheel. Dirichlet supplies infinitely many primes, and a finite lower bound on the target or the prime changes nothing. Any positive-depth affine Collatz certificate valid for the whole admissible class beyond a lower bound therefore remains valid at infinitely many aliquot images in that class. A concrete landed example is 177=3*59, s(177)=63, and the existing Collatz receipt joins 63 and the smaller Collatz seed 47 at 182. The entire marked seed class 63+256t has a guarded aliquot lift 3(59+256t) for prime 59+256t.

Four is sharp for covering all mixed classes **with fixed cofactors, one prime factor of multiplicity one, and infinitely many images per class**. Each cofactor fixes the parity of its image for odd p. Modulo 3, a zero slope hits only one class, and a nonzero slope with p!=3 hits exactly two. Thus each parity needs at least two cofactors. This is not a lower bound on arbitrary factorization banks.

A class of numbers can be an aliquot *output* without furnishing an aliquot *first-descent* certificate. In fact set g=gcd(r,M). If g is perfect or abundant, every n>g in r mod M is abundant: abundancy strictly increases on proper multiples. If g is deficient, there are arbitrarily large deficient representatives gp with p prime in the unit class r/g mod M/g, since sigma(gp)/(gp) tends to sigma(g)/g. There are also arbitrarily large abundant representatives: choose a product of primes A coprime to Mg with sigma(gA)/(gA)>2 (the sum of reciprocal primes diverges), then use the unit class p≡(r/g)A^(-1) mod M/g. Thus all dyadic classes, including each 20-bit class, have both first-step signs.

## The square-sum shadow distinguishes the negative-cycle shift

Let U=8^k, V=9^k, k>=1, m≡1 mod 8. The positive lifted start x=Um−5 follows k copies of 110 to y=Vm−5, where two more even steps are allowed and then an odd step. Here the last 110 need not end at an odd node; direct substitution gives v2(y)=2. While the old negative cycle supplies the shift +5, the [square-sum sidecar](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/05-knowledge/results/session82_decimal_aliquot_square_sum_20261028/SQUARE_SIGMA_EDGES.md) supplies a different test on the endpoints:

* x+y≡7 mod 8, so the unshifted endpoints never share a square-sum edge.
* Put m=(U+V)t² for any positive odd t. This automatically meets m≡1 mod 8 and gives (x+5)+(y+5)=((U+V)t)². The same real Collatz prefix therefore has an infinite family of square-sum edges **in the translated coordinates only**.

For odd k and t prime to 3, the square subfamily realizes exactly m≡8,5,2 mod 9, since U+V≡8 and the unit squares are 1,4,7. This is the set of positions of the archive's [signed −1,5,−7 vortex](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/05-knowledge/results/mod9_vortex_solfeggio_marked_carry_20261208/README.md), not a proof that the Collatz orbit cycles through the positions. At the spill the three labels coincide mod 3^(2k+1) and separate at 3^(2k+2), because y+5=3^(2k)m. So the lost address is exactly the second ternary digit *after removing the forced valuation*. An unmarked mod-9 check at the spill cannot read it.

For a separate mod-19 mark on this square subfamily, V/U≡13^k mod 19 and 13 has order 18. Thus U+V vanishes mod 19 exactly when k≡9 mod 18. There the square subfamily has m≡0; otherwise the allowable m are zero and a single coset of the nonzero squares, and all can be combined with any of the three ternary labels for odd k by choosing t with CRT. This prices compatibility with a proposed mod-19 mark; it does not identify it with the peer construction's table seam or with an actual joining vertex.

Replay: 92,202 mixed residue classes at a<=7,b<=5 matched the four-bank theorem. The square formulas were checked on odd multipliers for k<=35. The proofs are the affine identity, the prime guard, and the displayed congruences.
