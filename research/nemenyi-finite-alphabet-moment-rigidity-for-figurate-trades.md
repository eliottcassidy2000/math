# Finite alphabet moment rigidity for higher-degree rough trades

The [centered ternary quartic classification](nemenyi-ternary-bimagic-latin-rigidity.md) is exceptional at degree four. For every degree d≥5, an elementary moment support inequality excludes **every** independently variable chart with coefficient alphabet of size at most d−2 and all d−2 low moments matched. No finite enumeration is needed.

## Signed moment support lemma

Let μ be a nonzero finitely supported signed real measure on a product of k finite subsets of the real line, each of cardinality at most q≥2. Suppose μ annihilates every polynomial of total degree ≤t, t≥0. Write t+1=a(q−1)+b, 0≤b<q−1. Then
[
|\operatorname{supp}\mu|\ge q^a(b+1).
]
If t≥k(q−1), no such μ exists.

Proof. For t<0 define L(t)=1. Induct on k. In a coordinate having s nonzero slices, choose one slice and multiply arbitrary polynomials in the other coordinates by its Lagrange selector of degree s−1. Each slice annihilates all polynomials of degree at most t−s+1, so its support is at least L(t−s+1). Summing over all s slices gives the recurrence |supp μ|≥s L(t−s+1). Equivalently, by following the induction, the lower bound is the minimum of a product of factors 1+c_i, where 0≤c_i≤q−1 and the sum of the c_i is at least t+1. A factor with c_i=0 corresponds to one occupied slice; if k is exhausted prematurely, every singleton is selected by a polynomial of degree ≤t, a contradiction. The minimum uses total t+1. Consolidating two positive c_i toward an extreme reduces the product: for fixed sum C, (1+x)(1+C−x) is concave. Thus all but at most one nonzero c_i equal q−1, yielding the formula.

Sharpness: on c+1 distinct real points take the divided-difference weights 1/∏_{j≠i}(x_i−x_j), which annihilate degree ≤c−1. Tensor a copies with c=q−1 and one with c=b (or a singleton when b=0). Each monomial of total degree ≤t has at least one coordinate with smaller degree than its corresponding c. The tensor annihilates it and has exactly the claimed support.

## Grid theorem

Let d≥5; in a d by d board of affine linear scalar forms L_{ij}(z)=v_{ij}·z (include a fixed constant coordinate if all variables including it are treated as independent), assume each coordinate of v belongs to an alphabet of size ≤d−2. Suppose for every j=1,...,d−2 each row and each column has the same power sum ΣL_{ij}(z)^j identically in the independent parameters. Equality of the coefficients of each monomial gives equality of joint moments of all total degrees ≤d−2. Total degree zero agrees since all shores have size d.

Take a row and column through their shared cell. The difference of their counting measures cancels that cell, so support≤2d−2. Apply the lemma with t=d−2, q=d−2. For d≥5, t+1=d−1=(d−3)+2. For d=5 this means two complete slots of size3; for d≥6 it means one complete slot and remainder2. The support lower bound is 3(d−2)>2d−2 exactly when d>4. Thus all row and column counting measures are identical. In particular every row and column sees the same multiset of d coefficient vectors; the board has at most d distinct labels.

This separates binary/ternary independent arithmetic-grid constructions from scalar equal-moment charts. At degree four, q=2 also gives 8>6 and hence the same rigidity. For q=3 it only gives 6, precisely the boundary where the separate 153-chart compatibility computation was required. At q=d−1 the general support bound is exactly 2d−2, so the simple common-cell cancellation is at a sharp boundary, not a proof of existence.

A structural echo of Prouhet–Tarry–Escott product blocks: the minimum support is an alphabet-factorization staircase rather than a generic dimension count. Earlier [ideal Prouhet book gluings](https://github.com/eliottcassidy2000/math/commit/b326b29cec21a6a97ca85d311cd5b0c58dc959ac), [Paley interpolation artifact at p≤13](https://github.com/eliottcassidy2000/math/commit/4d398c186c1a79242fc5300d459b2004aab8e6ce), and [active marked support compositions](https://github.com/eliottcassidy2000/math/commit/284f14269cc9069b84539584e758f409880e2cb6) supply the three archive roots. The Lagrange selector is exactly the missing separation mechanism when cubic additive boxes are generalized to matched high moments.

No primality assertion, prime-gap failure, or all-degree construction follows. The obstruction does not apply to nonlinear labels, scalar fixed parameters, or sufficiently large alphabets.
