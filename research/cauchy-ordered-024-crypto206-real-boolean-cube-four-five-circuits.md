# Ordered 24/223 — the exact first affine circuits of the real Boolean cube

[000206 pinned README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000206-real-ldc-superpolynomial-length) scoped to its geometric cancellation illustration. We treat the ordinary affine matroid of {0,1}^n over R or Q, not a decoder or a security question.

**Theorem.** No three distinct cube vertices are affinely dependent. Every four-element affine circuit is a parallelogram with relation (1,1,−1,−1). Every five-element affine circuit has, up to sign and permutation of the five labels, the unique coefficient pattern
```
(2,1,−1,−1,−1).
```
Its five points are obtained from 0,111,100,010,001 (with the heavy coefficient 2 at 0) by copying, complementing, or adding constant coordinates, with all three nonconstant coordinate types present. Thus it is always an affinely embedded copy of the same three-dimensional cube circuit.

The exact unordered circuit counts are
```
C4(n)=(6^n−2·4^n+2^n)/8,
C5(n)=(8^n−3·6^n+3·4^n−2^n)/6.
```
At dimension 3 these give 12 and 8. At dimension 4 they give 100 and 160. At dimension 5 they give 720 and 2080.

Proof. Every circuit of m vertices has a nonzero real relation c with all m coefficients nonzero, sum c_i=0, and augmented vertex-coordinate matrix rank m−1. Each coordinate is a subset of the m labels whose coefficient sum is zero. If there is only one positive coefficient (or only one negative), it equals the sum of all opposite magnitudes, hence no nonempty proper subset can have sum zero. All physical coordinates would then be constant, impossible with distinct vertices. This also excludes m≤3.

For four vertices split coefficients 2+2 by signs. Apart from empty and full, a zero-sum subset selects one positive and one negative. Modulo complement choose it to contain a fixed positive. The constant row plus the number of distinct such subsets bounds rank from above, so rank three requires both negatives to equal that fixed positive. Then all four magnitudes equal. The two nonconstant subset types, each with its complement, must both occur by the rank condition. They also suffice: the constant row and those two mask rows are independent, and all labeled vertices are distinct. This is precisely a cube parallelogram.

For five vertices split signs 2+3. Modulo overall reversal select the two positive ones. Every nonconstant zero mask, after using its complement if needed, contains the first positive but not the second, and a subset of the three negative coefficients whose magnitudes sum to that first positive's magnitude. The constant row plus such distinct masks must span rank four, so at least three such subsets are needed. They form an antichain of the Boolean three-set because all magnitudes are positive. An antichain of size three in this lattice must be either all singleton subsets or all two-subsets: adding a singleton forbids the two pairs containing it and adding a pair forbids its two singletons, so mixed sizes cannot reach three. Either choice forces all three negative magnitudes equal; the positives must have magnitudes 1 and 2 in those units. Choose the smaller positive as the first to obtain the three singletons as the zero-mask patterns. The constant row and these three masks are linearly independent, and all five labeled columns are distinct. Thus all three types occurring is necessary and sufficient; since the resulting rank is four and the unique relation has no zero coefficient, the configuration is a minimal circuit. Complement each nonconstant coordinate if necessary to make it zero on the heavy label; its remaining pattern is exactly a coordinate of the given five-point model. This proves the classification even at arbitrary n.

Counting. In the four-point case there are exactly three partitions of four labels into two sign pairs, overall sign reversal identified. For each partition a coordinate has two constant choices and two complementary pairs of nonconstant choices. Inclusion–exclusion enforcing both nonconstant types yields 6^n−2·4^n+2^n ordered assignments. Divide by 4! and multiply by three.

In the five-point case there are five choices for the heavy label, four for the light positive label, and the other three are interchangeable negatives. Each coordinate has two constant choices and three types with two choices each. All three must occur. Inclusion–exclusion gives 8^n−3·6^n+3·4^n−2^n assignments. Multiplying by 20 and dividing by 5! gives C5. Each assignment counted has unique relation type, so the quotients count sets exactly.

Replay: exhaustive rank tests of all four- and five-subsets for n=2,3,4,5: 243,651 subsets, all counts agree. Rank tested modulo 101, which equals rational rank for these small 0/1 augmented matrices because every minor of size≤5 has determinant in absolute value <101 by Hadamard. Thus the replay is exact over Q and R.

## Archive joins
- [March six-point octahedral symmetry-line geometry](https://github.com/eliottcassidy2000/math/commit/84a158352c2cc537e42afbdb45160607e436cad2) builds higher geometry from intersections of relations. Here the four-to-five circuit transition has a literal new coefficient 2 and exactly one affine incidence type.
- [October cyclotomic parallelogram placement](https://github.com/eliottcassidy2000/math/commit/a95a2528b0b046e4e902f322f2501baa0895b106) uses four-cycle parallelogram relations and named directions. Our four-circuit theorem specifies when a relation on Boolean cube vertices really is a parallelogram; the five-circuit is a different primitive relation.
- [Odd-product crown parallelogram rigidity](https://github.com/eliottcassidy2000/math/commit/8bb383a106094b2f54aef14b6d05581fcf5ff16e) gets an exact product structure under a particular odd-group four-term seed. The present real affine circuit classification is a separate reason to distinguish the four-corner product from a five-point simplex-based relation.
- [Missed interaction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) retains a complete signed relation rather than pair magnitudes. The five-circuit illustrates precisely one heavy coefficient invisible to merely counting equal unit signs.
- Peer [genuine four-query sign-bank classification](https://github.com/eliottcassidy2000/math/commit/19ebde67e431a5b03c5cdcdd19af48f6b21ac36e) has all four coefficients of equal magnitude in its separate marked linear setting. Our theorem shows how a new magnitude arises in a homogeneous affine dependency at five vertices, not a decoder. The fresh Ferrers shell result similarly preserves the actual named geometric anchor, not only total span.

Standalone real affine cube geometry, no code-length or query lower bound is asserted.
