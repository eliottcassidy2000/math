# A tournament blowup delays every p-primary Smith observation by a prescribed number of digits

**Proved.** For every prime p and k≥1, there is an explicit t=p^k vertex tournament M such that replacing every vertex of H by a copy of M, with uniform arrows between copies, has out-Laplacian equivalent over Z_(p) to
```
t L_H  ⊕  I_(|H|(t−1)).
```
Thus every finite p-adic Smith exponent of the old Laplacian increases by k, and the zero factors stay zero. This can push the first arithmetic distinction between Laplacian-cospectral tournaments arbitrarily deep. It is a different operation from preserving existing depth under a cyclic shell, and it does not preserve the single-arc edit budget.

## An integral block basis

Take M=C→s, where s is a universal sink and C has t−1 vertices. In each replacement copy use its all-ones vector and the t−1 standard vectors supported off its sink, a unimodular basis. Constant-on-copy vectors carry precisely t L_H, since each old outgoing arc yields t outgoing arcs to the corresponding copy. Between-copy blocks have image in the constant-on-copy space. A vector off its sink stays off its sink under the within-copy Laplacian, where it is acted on by L_C+I: each vertex of C has one additional outgoing arc to s. Thus, putting the constants first, the full integer matrix is block upper triangular:
```
[ t L_H     * ]
[   0       ⊕_v (L_C+(1+t d_H^+(v))I) ] .
```
If L_C+I is invertible modulo p, every lower diagonal block is invertible over Z_(p). Block elimination gives the claimed equivalence. No information about the upper-right extension is needed after the lower block becomes a unit. This also shows directly that the ordinary out-Laplacian spectrum of the blowup depends only on the base spectrum and its score multiset.

## The sink gadget at every prime

For p=2 and k=1 take C to be a singleton. For k≥2, take C to be the carousel on t−1=2h+1 vertices, with h=t/2−1 odd. Modulo 2 its L_C+I is the circulant given by the polynomial
```
(h+1) − Σ_(j=1)^h Z^j = −Σ_(j=1)^h Z^j .
```
At Z=1 this is nonzero since h is odd. A common root with Z^(2h+1)−1 other than 1 would also satisfy Z^h=1, impossible by gcd(h,2h+1)=1. So it is invertible.

For p odd, let C be one source followed by the carousel of order t−2=2h+1 (allowing a singleton). The source diagonal of L_C+I is t−1, a unit; the other diagonal block is given by the polynomial (h+1)−Σ_(j=1)^h Z^j. At Z=1 its value is 1. For a hypothetical common root Z≠1 with Z^(2h+1)=1, the geometric-sum equation gives
```
Z^(h+1)=(h+2)Z−(h+1)=(Z+1)/2  in characteristic p,
```
since t≡0. Squaring and using Z^(2h+2)=Z yields (Z−1)²=0, a contradiction. This proves invertibility for the odd-prime gadget, including t=3.

## Strong cospectral examples and finite-depth consequences

Blowup of a strongly connected H of order at least two stays strong: a directed return through another copy allows travel in either direction inside a copy. If two base tournaments agree at every induced deck size ≤d, their uniform blowups also agree to d, by grouping samples by the induced tournament on their distinct occupied copies. If the base first differs at d+1, then the blowup first differs there with gap multiplied by t^(d+1), since a distinguishing sample must occupy d+1 distinct copies. If two equal-rank base Laplacians first differ in kernel cardinalities modulo p^r, the blowups first differ at p^(r+k). The new unit factors contribute nothing to these kernels. For exponent j>k, every old nonzero factor contributes min(j,k+e) = k+min(j−k,e), where e is the original p-adic exponent. The common nullity contribution is the same on both sides.

* [Hardy's strong 14-vertex pair](hardy_tournament_antipodal_laplacian_spectrum_smith_split_20261212.md) on list 0,6,3,5,6,0,5,3 has equal scores as multisets, matching six-decks, and equal out-Laplacian spectra, but ranks 12 and 13 mod 3. This gives strong cospectral six-deck twins on 14·3^k vertices agreeing in kernel counts up to 3^k and first differing at 3^(k+1). The old flip becomes t² arc reversals, not one.
* [Heraclitus's depth-six pair](heraclitus_tournament_antipodal_laplacian_full_smith_and_power64_20261212.md) on list 5,0,6,3,6,5,3,0 with the XOR-4 flip is strong and score-matched. Its old nonzero nonunit factors are (2,4,448) versus (2,4,224), with equal complex spectra. The t=2^k blowups preserve complex cospectrality and first differ **dyadically** at 2^(k+6); this seed is not asserted to be a six-deck twin and no first-depth claim across all other primes is needed.

Direct finite-ring elimination checked t=2,4,8 on the depth-six pair and t=3,9 on the rank-three pair, including the full predicted shifted local profiles. By contrast, [the cyclic shell preserving Smith depth](https://github.com/eliottcassidy2000/math/commit/254e25e5628ea2ecc0bcabfb04092cb1af5c031a) retains a one-flip seam rather than shifting every old elementary divisor.
