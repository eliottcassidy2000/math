# The uniform rail sieve survives arbitrary prescribed sign changes

The [fixed-sign packet sieve](fermat-signed-idempotent-squareclass-and-rail-packet-sieve.md) staggers roots by dilation. The [mixed triangle](fermat-mixed-signed-rail-odd-root-triangle_20261215.md), [mixed pentagon](fermat-mixed-rail-irreducible-pentagon-mod11.md), and [forest obstruction](fermat-mixed-rail-four-and-five-way-local-square-obstructions.md) show that simple pairwise root tests are insufficient at individual primes. The **lengths of root edges** nevertheless give a uniform sieve across all mixed words.

**Theorem.** Fix a rail with L≥1 rungs, any prescribed signs ε_i, and any nonempty set of t tested rungs. At an actual Fermat scale M with F=M²+1 a Fermat number, in an arbitrary real interval of length H the number of integer starting offsets following the prescribed rail and satisfying those t full square tests is
```
O_L((1+H/4^(L−1))^(1/2^t)).
```
The constant is independent of the rung, signs, window location and choice of t marked positions. No lower bound, unmarked-offset exclusion, or result on primality of Fermat numbers is claimed.

## The edge-length test

The affine recurrence 4h_(i+1)=3h_i+(ε_i−ε_(i+1))/2 gives one starting cylinder modulo 4^(L−1). There is exactly one cylinder because after n steps the numerator has odd leading coefficient 3^n; the new divisibility modulo 4^(n+1) selects one of the four lifts of the old cylinder. In its coordinate u, write h_i=a_i u+b_i with a_i=3^i4^(L−1−i), b_i integral. The tested polynomial is
```
Q_i(u)= F − (a_i u+b_i−M)^2.
```
Work over an algebraic closure modulo any prime p∤6F. Each tested factor has two distinct roots, and the directed difference of its roots is 2√F/a_i. Offsets b_i move the two roots together, so they do not change the difference. If a nonempty product of distinct tested factors were a square up to constant, the multigraph of those root edges would have all degrees even. Take a nonempty Eulerian circuit in one component and telescope its signed differences. Since each edge is used once, this gives
```
sum_i e_i 3^(L−1−i) 4^i = 0 mod p,
e_i ∈ {−1,0,+1}, not all zero.
```
As an integer the sum is nonzero: its largest active index supplies the unique least 3-adic valuation. Its magnitude is at most 4^L−3^L. Thus for p>4^L−3^L, p∤6F, every nonempty product has a root of odd multiplicity. This argument allows *arbitrary individual root coincidences* and uses no centered-rail symmetry.

## Exact role of the root graph at smaller good primes

At any p∤6F, let the t root edges form a graph G over the algebraic closure and let r be its mod-2 incidence rank. Relations among the root parities are precisely its cycle space. A relation on an odd number of edges has constant squareclass −1, since the leading term of each edge polynomial is minus a square. If −1 is nonsquare and some cycle is odd, every simultaneous square residue is among the at most 2t roots. Otherwise, away from roots, choose r independent edges and apply the character-sum test to those r; the remaining character constraints follow. The number of allowed residues is then p/2^r+O_L(√p), allowing zeros. This explains what an odd root cycle does at the first digit and why a root forest can still have a finite local lifting obstruction that the incidence rank does not detect.

## Larger sieve

For primes above the fixed edge-length cutoff and not dividing 6F, expansion of the t square indicators and the [quadratic character-sum bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) give at most ν(p)=p/2^t+O_L(√p) admissible residues. Replace the actual number of residues by this upper bound; if any admissible residue set is empty there is nothing to prove. The reciprocal error is summable against log p. The excluded small primes have a cost depending only on L. If F=2^(2^r)+1, each prime p dividing it has ord_p(2)=2^(r+1), so p≥2^(r+1)+1; hence Σ_(p|F)(log p)/p ≤ log F/(2^(r+1)+1)=O(1) uniformly. The denominator in [Gallagher's larger sieve](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/18/0/97714/a-larger-sieve) is therefore ≥2^t log Q−log X−O_L(1) for X=1+H/4^(L−1), using primes through Q. Choose Q=C_L X^(1/2^t) with C_L large enough to make it positive and bounded below. The numerator is O(Q), proving the bound.

This is the same larger-sieve exponent as for a fixed sign word without switches, now for all prescribed mixed words. It does not replace direct first-digit or deeper local contradictions at small primes; those can instead eliminate individual words entirely.
