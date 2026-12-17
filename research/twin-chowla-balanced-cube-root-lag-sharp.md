# The sharp cube-root cross-root lag, even at near-perfect balance

[Heraclitus's two-shore lag law](https://github.com/eliottcassidy2000/math/blob/4c5d18611a61c92e18e4b24b09640d3c8185d094/research/heraclitus-twin-chowla-balanced-root-exact-lag-incidence.md) requires q|h(h−1)(h+1) for roots of 4u²=1 mod odd q separated by h, and gives their named caps. Its q=13,485, R=155, h=30 example is the first member of a sharp infinite family.

If h≥2, then q≤h(h²−1)/2, since the cubic is even and q odd. The factor 2 improves to 8 when h is odd, since one of h−1,h+1 is divisible by 4 and both are even. Thus h>(2q)^(1/3). Lag one is impossible under a cap R<q because it forces one shore to be q. A circular gap is measured in its shorter direction; reversing the ordered pair does not change the two caps.

For every odd k≥3 put A=k(k+2), h=2A, B=h−1, C=h+1, q=ABC=h(h²−1)/2, and R=(k+2)(h+1). The three odd factors are coprime and are exactly the q-parts of h,h−1,h+1. The unitary split k,k+2 of A supplies two ordered pairs at lag h by the cited incidence law, and the same law shows this is their exact minimum cap: the larger factor of any split is odd and at least √A, which lies strictly between k and k+1. The smallest possible larger factor is therefore k+2; only the two indicated splits attain it. Every 2≤j<h violates the cubic bound for this q even without a cap, so h is the first lag at R. Both R/√q→1 and h∼(2q)^(1/3).

There is an additive obstruction at the saturated cubic edge. For q=h(h²−1)/2 odd and h≥6 even, A=h/2>1 is odd. Any unitary split has distinct odd factors, the larger D and the smaller at most D−2. Therefore D−√A>1, and the incidence law gives R≥D(h+1), hence R−√q>h+1. For the family, (k+2)−√A=1+O(1/k), giving R−√q∼h. The same construction is thus sharp both for the asymptotic lag and for the asymptotic excess cap at the saturated edge.

The named split is indispensable, just as in the [square-owner masks for full-octave pooling](https://github.com/eliottcassidy2000/math/blob/c905d85181f96030dffda9bb6c2b9a02e68f746d/research/twin-chowla-square-owner-balanced-octave-interface.md), but here it controls the distance between occupied root slots, not just the weight carried by each slot. This is a sharp incidence constraint, not cancellation of shifted Liouville signs.

Finite replay: enumerated all unitary splits for odd k=3,…,19 and checked all 2≤j<h for these moduli (3,036 smaller-lag tests). The argument above is uniform.
