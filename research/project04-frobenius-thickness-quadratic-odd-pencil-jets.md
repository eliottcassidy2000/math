# Frobenius thickening in the quadratic-versus-odd pencil test

The [characteristic-zero quadratic-versus-odd jet test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4cfc75859891ab2488eccf1716434e71f0cd8efa/sources/project04-incomparable-two-odd-hidden-index-jets.md) has a precise characteristic-p comparison. Let n=2r+1≥3, p>n, and let the moving degree d be divisible by 2n. The constants are algebraically closed of characteristic p. The two promised indices are d/2 and d/n, and the reduced polynomials are monic irreducible of total degrees 2 and n. There is no observer-dimension witness.

Write d/(2n)=p^s c with p∤c. A jet of raw thickness h contributes **effective thickness ceil(h/p^s)**, at the same base point. Two such candidates can agree iff the effective schedule uses at most two distinct points, each effective thickness is at most r+1, and its total effective thickness is at most 2r+1. Thus a common p-power in the hidden indices retains ordinary fiber information but coarsens the higher jets by an exact integral scale.

## Why the common frame loses exactly this many digits

The difference of the raw characteristic polynomials is
```
P^(d/2) − Q^(d/n) = ((P^n)^c − (Q²)^c)^(p^s).
```
At a finite base point, the t-adic valuation of the right side is p^s times that of the parenthesis, coefficient-wise by Frobenius. Taking a c-th power on monic polynomials is injective in every truncated base ring, because their first unmatched z-coefficient is multiplied by the unit c. Thus the raw requirement is precisely equality of P^n and Q² at the effective jets. This divides *valuation orders*, not the number of named base points.

The characteristic-zero proof of the latter test still applies. Two effective orders make the affine centroids consistently equal, since 2,n are units. After centering the quadratic is z²+A; the first omitted term of the monic square-root series has coefficient binom(n/2,r+1)A^(r+1), a unit times that power because p>n. The rest of the necessity uses degrees and irreducibility. For sufficiency take the same quadratic with two simple base roots and the same odd polynomial part plus (t−a)^r(t−b)^(r+1); the single Newton slope of denominator n proves irreducibility just as before.

These plane-series comparisons can use separable covers for the prescribed index even when that index is divisible by p: over either normalized plane field, choose a rational function π with a simple zero and use the Eisenstein equation X^E+π X+π at that zero for index E>1. It is separable even when p|E because its derivative is then π. Index 1 needs no cover. This is a geometric scalar model, not an identification of raw mixed-characteristic rings.

## Exact raw-volume tradeoff

With N distinct reports, e erasures, t substitutions, k=N−e−2t>0, and u=p^s, the sharp total raw thickness is
```
k=1: N (u(r+1)+1),
k=2: min(1+(N−1)(u(r+1)+1), N(ur+1)),
k≥3: N.
```
This is the characteristic-zero effective allocation translated by the least raw length u(a−1)+1 that has effective order a. For example at characteristic 5 and moving degree 30 with promised indices 10 and 15, one wrong whole jet costs exactly 24 total thickness with four probes (four length-six jets), versus 8 in characteristic zero. Five ordinary probes cost five in either characteristic. The difference is the shared Frobenius scale, not a new coinciding base point.
