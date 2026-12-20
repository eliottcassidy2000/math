# A partial fifth arm can use nearly half the protected wheel bound

In the [four-arm Pell chart](https://github.com/eliottcassidy2000/math/blob/3113ccdf2b782469c2a9022163fb211f94019163/research/gauss-gilbreath-pell-partial-fifth-ramp-unbounded.md), the prefix-counting argument gave K≥(1/16−o(1)) log log H. The exact opposite-sign geometry and an interval character estimate give instead
```
K ≥ (1/2−o(1)) log log H
```
along explicit Pell suborbits. This is a lower bound on an all-prime-admissible partial arm, not an upper bound on its true length or a consecutive-prime construction.

Take H=J+1, with u²−2J²=−1 and J≡1 modulo every odd prime ≤W, as before. At those primes appending a fifth prefix still adds nothing outside the first residue image. At larger primes write C=8J²+2, E=8(J²−1); the five requested nonsquare forms are z, C−z, z−E, C+E−z, z−2E.

Outside an opposite-sign collision at a prime p≡3 mod 4, combine duplicate factors and use the ordinary Weil character-sum bound. The count of common misses among the full five images is p/2^r+O(√p) with r≤5, uniformly in J. Thus for large enough W there are at least two, so the separate initial zero leaves one. The opposing root differences, up to sign, are C, C+E, C−E=10, and C−2E. The first is harmless as −1 is square if C vanishes; the second is harmless by the Pell identity 8J²−3=(2u)²+1. For p>W only C−2E=0 at p≡3 mod 4 requires a partial-prefix treatment.

## A late square at every remaining bad prime

At such a prime the constants reduce to C=20, E=10. Use z=20+(2j+1)² with j in an interval just below (p−1)/2. The second discriminant is then −(2j+1)², a nonsquare when j is not exactly (p−1)/2. The other three *completed* arms miss this phase whenever
```
(2j+1)²+20, (2j+1)²+10, 10−(2j+1)²
```
are all nonsquares. At p>W>5 the three polynomials have disjoint simple roots over the algebraic closure, so every nonempty product is squarefree of degree at most six. Expand their nonsquare indicators on an interval I in j. By the [Weil bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) and Fourier completion each nonconstant sum is O(√p log p): the complete untwisted sum obeys the multiplicative bound, and the nonzero additive twists can be written as additive sums on y²=F(j). The function j has poles of order at most two on that curve, so no Artin–Schreier degeneracy occurs for p>2. The interval Fourier coefficients have normalized l1 mass O(log p) by the geometric-series bound. Removing roots loses only O(1). Thus there are |I|/8+O(√p log p) passing j.

Choose I of length A√p log p immediately below (p−1)/2, with A an absolute constant large enough for at least two passing j. On j=0,…,(p−1)/2 the values (2j+1)² are distinct. Hence these two phases have not appeared among the fifth-arm indices 2,…,K+1 provided K+1 lies below I, and the initial point removes at most one. This works simultaneously for all p>W when K=floor(W/2−A'√W log W), with a larger absolute A', since p/2−A√p log p is eventually increasing.

Finally the Pell repeat exponent is bounded by the product of p+1 for p≤W, as in the [earlier cost proof](https://github.com/eliottcassidy2000/math/blob/3113ccdf2b782469c2a9022163fb211f94019163/research/gauss-gilbreath-pell-partial-fifth-ramp-unbounded.md). Thus log log H≤(1+o(1))W, and this choice gives the claim. The added stages still have the single left spike from the second row, so the height remains H−2 at depth 4H−7+K.

Connections: [Hadamard's exact odd-prefix cutoff](https://github.com/eliottcassidy2000/math/blob/8ee429fea17fd68b92fa3e845bf89f38a0657379/research/hadamard-gilbreath-fifth-traversal-odd-prefix-cutoff.md) keeps the root index named; [Weil's unequal-turn partial obstruction](https://github.com/eliottcassidy2000/math/blob/f667e5e36ddc3bf6dfaa16d371bf755ef44fff8a/research/littlewood-gilbreath-inert-cutoff-partial-unequal-fifth-arm.md) identifies the same dangerous opposite roots; [the marked first-hit cones](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536) distinguish an eventual hit from one inside the retained prefix.
