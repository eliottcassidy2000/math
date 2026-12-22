# A finite arithmetic analogue of Poveda's factor-surjectivity step: exact CRT height decoding

2026-12-22. Source input: Alejandro Poveda, *The Failure of the Ultimate-L Conjecture*, supplied 18-page manuscript, especially Lemmas 2.6, 2.12, 2.17, and Theorems 3.4/3.7. The manuscript claims Tower Sealing under a supercompact and a proper class of Woodin cardinals, and derives incompatibility with Ultimate-L. This note does not independently validate the large-cardinal argument.

The technical mechanism is stronger than local compatibility. Lemma 2.6 lifts a lower restriction exactly by taking a hull; Lemma 2.12 covers any target object by a named small set in the generic structure. Lemma 2.17 still must establish surjectivity of the ultrapower comparison map. The full tower decodes the covered object's ordinal address by order type; in the countable tower it codes the address in a stationary partition read from a supremum. Only then are the bounded extensions identified. Section 3 also distinguishes preservation of existing real witnesses from producing complementary witnesses in every further extension.

Here is an exact finite arithmetic analogue of the difference between coverage and decoding. It improves the standard sufficient projective rational reconstruction bound M>2H² to the sharp boundary, with a complete description of all residual ambiguity. The special obstruction is the Gaussian norm of two consecutive integers, not a generic small denominator.

## Theorem

For H>=2 and d>=2, let X_H be rational projective points represented by primitive integer vectors v in [-H,H]^d, with v and -v identified. For M>=2 use the reduction in projective space over Z/MZ (equivalence of unimodular vectors by a scalar unit). Set
```
M_* = H²+(H−1)² = 2H²−2H+1.
```
If M>M_*, the reduction X_H → P^{d−1}(Z/MZ) is injective. At M=M_* there are precisely (5^d−2·3^d+1)/4 double fibers and no larger fibers. Every nontrivial ambiguity consists of two points related by a signed 90-degree Gaussian rotation on two row types. For d=2,3,4 the double-fiber counts are 2,18,116 regardless of H.

## 1. The exact upper threshold

Suppose v,w have equal projective reductions but are not the same rational line. All 2x2 minors of the two-column matrix [v,w] are divisible by M, and one is nonzero. Each has absolute value <=2H². Since M>M_* and H>=2 implies 2M>2H², a nonzero minor has absolute value M itself. A minor exceeding M_* must have opposite-signed products, one of absolute value H² and the other either H² or H(H−1); all other product combinations are at most H²+(H−1)². Thus the only possibilities above M_* are 2H² and H(2H−1).

For the latter, after swapping columns/rows and changing signs, one vector has entries H,H at the selected two coordinates and the other H,−(H−1). Divisibility by M implies divisibility by H of every minor. Pair the coordinate of magnitude H−1 in the second vector with each other coordinate; gcd(H,H−1)=1 forces every entry of the first vector to be divisible by H, contradicting primitivity. For M=2H², normalize the two rows to (H,H),(H,−H). Any other row (z,c) must satisfy c−z and c+z divisible by 2H. Their absolute values are <=2H; it follows that z,c are multiples of H, again contradicting primitivity. This excludes all M>M_*.

## 2. Sharpness and classification at the threshold

Take v=(H,H−1,0,...), w=(−(H−1),H,0,...). They are primitive and distinct; their one nonzero 2x2 determinant is M_*. Since H is a unit modulo M_*, they really do have the same projective reduction, not merely vanishing minors.

Now suppose M=M_* and a nonzero determinant occurs. It has absolute value M_*; to attain this sum of two products, one product has both factors of absolute value H, the other both H−1 (if neither product is H², their sum is at most 2H(H−1)<M_*; if the other contains H its next smaller value is <=H(H−2)). The two anchor rows thus have the form
```
(H,−(H−1)), (H−1,H)
```
up to independent row signs, a row interchange, and the alternative orientation obtained by negating the second column. They are perpendicular with common squared norm M_*.

For any other row u=(z,c) let its determinants with the two anchors be M_*a,M_*b, a,b integers. The perpendicular-anchor Pythagorean identity gives
```
||u||² = M_*(a²+b²).
```
But ||u||²<=2H²<2M_*, hence (a,b) is zero or one of the four signed unit coordinate vectors. Therefore u is zero or one of the two anchor rows up to sign. Both types must occur to give a nonzero minor. The possible ordered signed vector pairs are exactly the two five-symbol banks
```
{0, ±(H,−(H−1)), ±(H−1,H)}
{0, ±(H,H−1), ±(H−1,−H)}
```
with both nonzero row types used. The banks are disjoint for H>=2 and count 2(5^d−2·3^d+1) ordered signed pairs. Each pair is primitive and has an invertible anchor coordinate at every prime dividing M_*.

Given one signed vector v in such a pair, its partner w is unique up to overall sign: coordinate magnitude H or H−1 specifies the row type, and then the row sign specifies w once an orientation bank is chosen. Hence no projective fiber can have more than two points. Each double fiber contributes exactly eight ordered signed nonproportional pairs (two orders and two independent signs), proving the count (5^d−2·3^d+1)/4.

Finite replay: for every H=2..5 and d=2..4 enumerate primitive vectors, normalize a coordinate invertible modulo M_*, and count ordered nonproportional pairs in each residue bucket. Results 16,144,928 for d=2,3,4, independent of H, as predicted. Any ambiguity without an invertible coordinate is excluded analytically by the anchor argument.

## 3. Transport dictionary and a genuine sealing condition

If finitely many pairwise coprime local moduli give projective residue data, take their CRT product M; their common global height-H lift, if it exists, becomes *unique* exactly past this threshold (uniformly over all data). If an arbitrarily large family has the finite-intersection property for primitive height-H lifts, the finite carrier X_H yields a common lift. Once one finite subpacket has product >M_*, its sole lift is forced by every remaining finite compatibility check. This is a bounded arithmetic factor-injectivity/decoding test, not a theorem that local Smith data provide the required jointly compatible lift. With unbounded heights, the argument cannot even start. Poveda's factor-map surjectivity is a different and much stronger infinite set-theoretic operation; the analogous obligation here is to establish common bounded lifts before decoding.

Archive transfers:
- [June S670 ultrafilter metagraph sheaf](https://github.com/eliottcassidy2000/math/commit/eda11cca2f79a6cc710a9c7cd07813b6fcae973e) distinguishes a Boolean filter on named tilings from a quotient class in which its choice leaks. The exact double-fiber census is an arithmetic version of where quotient data still leak an address.
- [Marked projective evaluation height at fixed Smith/determinant](https://github.com/eliottcassidy2000/math/commit/ae5989cd697fb384aa3964dd33c45e76404275c1) requires the actual marked evaluation ray. The new result prices how much aggregate CRT modulus suffices to recover a *whole primitive projective ray* rather than just its local kernel.
- [June S672 Paris-Harrington ultrafilter coloring rank and endpoint half-filter synthesis](https://github.com/eliottcassidy2000/math/commit/ff382c3eec7b1ba066743124e3d1d0ca986a0647) distinguishes surviving coherent addresses from apparently pure marginal shells. Our five row symbols are a complete address alphabet for the last two-ray ambiguity, with a uniform height bound making extension finite.
- [July CRT-ray pole necessity](https://github.com/eliottcassidy2000/math/commit/2029b8df983e63ae5431b19493d37f796cfe524d) warns why no uniform absolute height follows merely from modular periodicity; the reconstruction theorem expressly takes height as an input.
- [Curved Habiro dense primes and free ultrafilters](https://github.com/eliottcassidy2000/math/commit/1ef9971d0f8cb616fa26f57a03e703fc08852a1d) is a different exact Boolean-address extension theorem: the trace map is onto but not asserted injective. This is the complementary issue to the sharp finite decoder.

The number M_* also equals 2 times a triangular number of index H−1 doubled plus 1, namely 4*T_(H−1)+1. Its first values 5,13,25,41,61,85 relate to the repository's repeated consecutive-square/Pythagorean/prime-wheel themes: modulus 25 is composite and the sharp ambiguity is still present, so primality is irrelevant to this decoder. The Gaussian rotation is a genuine two-column identity, not a claim about absolute shtukas or the Ultimate-L conjecture.
