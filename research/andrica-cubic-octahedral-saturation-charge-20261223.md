# Octahedral saturation cannot cluster in actual cubic rough-triprime Gram graphs

Advance the [Fano-free third-moment fence](andrica-fano-free-cubic-gram-third-moment-fence-20261223.md), using Parmenides' concurrent [Pasch local bound](https://github.com/eliottcassidy2000/abstract-structures/blob/fa3b779c0feab582e3bfd6258afb5cd15016b2a7/frontier/andrica-triprime-pasch-local-rank-bound.md). The stronger bound is tr G^3 <= (207/2)v=103.5v, leading to an excluded core size coefficient 0.3786786022194493 log P. Work on the **prime-row graph** BB^T, not the column graph: its triangle decomposition is actual products. The two Grams have identical spectra, so the previous cofactor method still applies.

Assume as before a full-rank square incidence basis of distinct squarefree triprimes in (P,P+H], H<=2 sqrt(P)+1, linearity, maximum row degree 3. Then B is cubic on both shores. Write G=BB^T=3I+A. A is a 6-regular simple graph whose edges partition into triangles.

## 1. A literal Pasch is forbidden

Suppose four triples on distinct prime labels have shapes {0,3,4}, {0,5,6}, {1,3,5}, {1,4,6}. Taking the ratio of products in each of the three pairings bounds the log ratio of each of three distinct prime pairs by epsilon=log(1+H/P). For example the first two divided by the last two equals (q0/q1)^2; the other divisions force q3/q6 and q4/q5 similarly. Since every one of the six primes belongs to a pair, a prime <=(P+H)^(1/3) (present in any one triple) has a partner within an absolute distance <=(P+H)^(1/3)(exp(epsilon)-1)=O(P^(-1/6))<2 for large P. Impossible.

At any vertex x, its six neighbors are paired by its three product triangles. Additional triangles entirely among the neighbors choose one member from each pair, so their choices are binary 3-cube vertices; linearity requires Hamming distance at least 2. Two such choices at distance 2, together with the two central triangles belonging to the positions where they differ, form the forbidden Pasch. Hence any two additional triangles must be opposite on the cube, and at most two exist.

If there are a entirely internal additional triangles and b other triangles with two neighbor vertices and one outside the closed neighborhood, then 3a+2b<=12 (each of six neighbors has two slots left). The number of edges in N(x) is e(x)=3+3a+b<=12. Equality needs a=2, b=3, with opposite internal triples. Every neighbor then has one edge to its partner, two to the other members of its additional triple, and one more from the three exterior triangles; thus N(x) has degree 4 throughout, and is the octahedral graph K_(2,2,2).

## 2. Two saturated vertices force a forbidden eight-point core

Call x saturated if e(x)=12. Its closed neighborhood has seven vertices; the six neighbors each have precisely one edge leading outside. Suppose a neighbor w is also saturated. Its four common neighbors with x lie inside the closed neighborhood of x. Its sole exterior neighbor t, in the octahedral N(w), is not adjacent to x, so must be adjacent to all four common neighbors. They all use their sole exterior neighbor on t. Thus t is connected to at least five of the six neighbors of x.

Let w' be the sixth neighbor, opposite w in N(x). If t is also adjacent to w', all eight vertices are saturated in degree and form an entire component K_(2,2,2,2). Otherwise t and w' each have one exterior edge beyond the eight sites, and they are nonadjacent. The two edges cannot belong to any crossing triangle: a triangle crossing a cut uses exactly two crossing edges, which must have either a shared interior endpoint or two adjacent interior endpoints. Contradiction. Therefore adjacent saturated vertices force precisely the eight-point component.

That component has full-rank Gram: A eigenvalues 6 once, 0 four times, -2 three times, so G eigenvalues 9,3,1 with these multiplicities. Its eight rows correspond to exactly eight columns (degree count). The smallest singular value is 1; solving B^T z=t with centered logs as before gives ||z||_2<=sqrt(8) epsilon. Thus distinct primes in the component would all be in an interval of width 2P^(1/3)sinh(sqrt(8)epsilon)=o(1). Impossible for actual sufficiently large P.

The saturated vertices consequently form an independent set S.

## 3. Charge the unsaturated receivers

For nonsaturated y, any saturated neighbor x has four common neighbors with y, since N(x) is octahedral. In N(y) it therefore has degree 4. Three independent saturated neighbors would each have at most three other available neighbors in a six-point neighborhood, impossible. Thus every nonsaturated vertex receives at most two edges from S. Count 6|S|<=2(v-|S|), so |S|<=v/4. Consequently
  sum_x e(x)<=12|S|+11(v-|S|)<=45v/4.
  tr A^3=2 sum_x e(x)<=45v/2.
  tr G^3<=81v+45v/2=207v/2.

This improves the earlier local 105v bound by a genuine nonlocal saturation charge, inspired by the seven-node overlapping-block and Petersen-seam arguments. It does not assert sharpness.

## 4. Cofactor consequence

Use the same positive Hermite remainder b=(1/9-1/2+14a)/49=0.0037015247353505234, a=(3.5-log(9/2))/49. For deleted row and column, m=v-1, delta=3-B_ij in {2,3}, the Gram minor XX^T satisfies
  sum (lambda-2)^2(9-lambda) >= (15/2)m-207/2-77delta.
Thus all cofactors are bounded by C beta^m for absolute C and
  beta=24^(1/7) exp(-15b/4)=1.55290438182277.
Use adjugate and the same marked centered-log inequality to exclude actual full-rank cubic linear cores of v <= (1/(6 log beta)-eta) log P for all eta>0 and sufficiently large P. The new coefficient is 0.3786786022194493. No coverage-to-core theorem is claimed.

## Checks and connections

Exhausted the 256 binary 3-cube subsets: counts at independent subset sizes 0,1,2,3,4 are 1,8,16,8,2. Also scanned 980 linear cubic circulant incidence boards with 8<=v<=70, 3<=s<=min(20,v-2), offsets {0,1,s} and six distinct directed differences. Two boards had adjacent saturated vertices (the excluded eight-point components); the other 978 satisfied the saturation charge, with max average neighborhood-edge count 10 in this particular family. These tests supplement, not replace, the proof.

- [One-fault Petersen cuts](https://github.com/eliottcassidy2000/math/commit/fdce6ec19750c50ae18c199da97b5ed3ff8ef0fb): two crossing edges need named compatible endpoints, not just even cut cardinality.
- [Pythagorean pair-space resistance](https://github.com/eliottcassidy2000/math/commit/107589a2be7573ac2f2051a24a0778dcab855ed0): the Pasch ratio pairs transport the same physical primes at bounded cost.
- [Integer-carry cube/Petersen shared-prime incidence](https://github.com/eliottcassidy2000/math/commit/bd65f112cde2a28c4d62c05eb0764a2ba3280dd8): retained label incidence distinguishes integral and parity-compatible joins.
- [Erdős's smallest singular value bound](https://github.com/eliottcassidy2000/math/commit/a0bad4f841cf896d3d298c5f3d16bf0684129ed7) suggests proceeding from the explicit small inverse blocks to actual local conditioning beyond logarithmic size.
