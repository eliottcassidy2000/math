# Vanishing order determines the least switch-cover budget at every row

Use the zero-padded static cover model of [Cauchy's dyadic cluster law](https://github.com/eliottcassidy2000/math/blob/2b0de5a71d3396e3a21da65ea465924bec507797/research/gilbreath-arbitrary-switch-cluster-dyadic-affine-cover.md). Let a(X) be any nonzero binary switch polynomial, D=1+X, and v be its order of vanishing at X=1. Let C count the minimum vertex cover of the path edges occupied by its coefficients; let w count occupied edges.

**Pointwise optimality and rigidity.** For every j≥0,
```
C(D^j a) ≥ C(D^(j+v)).
```
Thus the pure difference cluster D^v minimizes the cost through **every** horizon, not just dyadic ones, at fixed vanishing order. Moreover the asymptotic normalized dyadic cover coefficient is one exactly for translates of D^v. A noncanonical cluster has a strictly positive leading-order penalty, not just an additive start-up cost.

## Local multiplicity bound turns a weight estimate into a cover estimate

Any polynomial f with D-order n has w(f)≥2^popcount(n). For a direct induction use f=f0(X²)+X f1(X²) = (f0+f1)(X²)+D f1(X²). The two orders in the last sum have opposite parities and cannot cancel. At n=2u, f0+f1 has order u and its weight is at most w(f); at n=2u+1, each f0,f1 has order u, so their weights add to at least twice the induction bound. Order zero is immediate.

A path cover uses at least w(f)/2 vertices. It also uses at least one per nonzero run, and the number of runs is w(Df)/2 (count both run boundaries). Therefore it uses at least the larger of the two multiplicity bounds for f and Df, each divided by two. If n is even the second bound is 2^popcount(n); if n is odd the first bound is 2^(popcount(n)−1). These are exactly the Lucas-mask cover counts of D^n: at even n all edges are isolated, and at odd n their runs all have even length. This proves the inequality row by row.

For T=2^m≥v with m≥1, the sharp horizon minimum is the one-pulse cost through T plus its cost through v. Indeed the first v canonical rows are dropped and replaced by rows T through T+v−1; each is two noninteracting copies of its low row. In the sole case where copies touch, the low row has even run length and the cost still doubles.

## When the leading coefficient is minimal

Translate away any leading zeros and write a=D^v b. If b is not a monomial, its weight is odd and at least three, so C(b)≥2. Choose a power of two Q≥v strictly larger than the diameter of b, and T=2Q large enough for the cluster block law. At row j=Q−v we have D^j a = b+X^Q b, two separated copies of b; the canonical comparison is two singleton pulses. Increase Q if necessary to leave a zero at a boundary. Both words fit in a length-T block with at least one separating zero between translates.

At rows j+sT, 0≤s<2^m, Lucas factorization replicates these words in disjoint blocks. The excess on those rows alone is precisely 2(C(b)−1)·3^m, and every other row has nonnegative excess by pointwise optimality. Dividing by the one-pulse cost through 2^m T and taking limits gives a strictly positive gap of at least (C(b)−1)/3^(log2(T)−1). Translates of D^v have coefficient one because shifting time by v changes only O(1) cost. This proves the claimed rigidity. It does not assert that this quantitative gap bound is the best possible uniform gap.

## A separate uniform gap for Hamming work

For total Hamming work normalized by 3^m at horizon 2^m, the limit W(a) exists by the same block calculation as the cover law (run h has weight w(L)+w(R)+(h−1)w(L XOR R)). Multiplication by D^v leaves W unchanged, since fixed end slices have bounded weight. The pure monomial case has W=1, and every nonzero polynomial has W≥1 by the multiplicity bound. Every **noncanonical** cluster has W≥4/3, sharply.

Strip D^v and remove dyadic dilations until its odd-weight quotient b has both parity rails b0,b1 nonzero; dilation leaves W unchanged, as follows directly from the recursion below if one rail is zero. The even and odd time layers give the four smaller tapes
```
3W(b) = W(b0)+W(b1)+W(b0+b1)+W(b0+X b1).
```
Both sums are nonzero because only one rail has odd Hamming weight. Each of the four terms is ≥1. For b=1+X+X² the four smaller tapes are pure derivatives or monomials, attaining 4/3. This is a weight gap; it is not a claim of a uniform 4/3 gap for the cover itself.

## Arbitrary horizons, if only a numerical cover is needed

The block law yields a short digit algorithm beyond dyadic horizons. With its per-low-row constants C1,A,B, even block index 2s contributes C1 times the weight of the Pascal mask of s; odd block 2s+1 contributes 2A times its weight plus B times its run count. The cumulative weight and run functions through indices n−1 obey
```
W0(2n)=3W0(n),            W0(2n+1)=3W0(n)+2^popcount(n);
R0(2n)=W0(n)+R0(n),       R0(2n+1)=W0(n)+R0(n)+2^popcount(n).
```
For horizon qT+r use those cumulative functions at ceil(q/2) and floor(q/2), then add the r available low rows in block q. After preprocessing low-row blocks this is logarithmic in the horizon's size. Together with the pointwise inequality, this separates how to price a supplied cluster from how to choose one with a given vanishing order. Neither operation certifies a cap on the infinite prime wall.

[Standalone replay](https://github.com/eliottcassidy2000/math/blob/7c5fa4ea03d4f088b158f9c032554f01067de351/04-computation/gilbreath-cluster-order-and-arbitrary-horizon.js) verifies 7,896 pointwise comparisons, 2,550 arbitrary-horizon computations, and leading-cover equality against the translate classification on all 255 nonzero switch polynomials of width at most eight. The equality and inequality proofs are not limited to the census. The arbitrary-horizon computation uses O(log H) arithmetic steps in horizon value H once the finite low-row constants are summed.
