# Equivariant first-tail coordinates and the regular six-jet escape module

In characteristic 5 at exponent 2, the three original Witt charts admit a **single S3-equivariant polynomial choice of first tails**, retaining all three raw valuations. This identifies the first new order-75 quotient at weight 121 in the first-two-digit subring: it is the **regular S3 representation**, with one invariant line, one sign line and two standard copies. At p=3 the same type of coordinate change (heads fixed, change each first tail by a degree-p head polynomial) is impossible.

## A quinary chart that straightens both the valuations and S3

Use the [actual two chart generators](https://github.com/eliottcassidy2000/absolute-shtuka/blob/89009acbc11ebb0296eedb9be3686431d6106155/sources/witt-order75-weights116-117-transported-cap-and-s3.md). Write x,y for heads, A,B for their first tails, and u=x−y. The swap s exchanges the two Witt slots. The signed shear t sends (x,y) to (u,−y), with
```
t(A)=A−B+C,  t(B)=−B,
C=x^4 y−2x^3 y^2+2x² y³−xy^4 = xyu(x²−xy+y²).
```
Use the new coordinates
```
F(x,y)=3 x³y(x−y),      G(x,y)=F(y,x),
a=A+F,                 b=B+G.
```
Then s exchanges a,b and t sends them to a−b,−b **exactly**. Indeed G(u,−y)=−G(x,y), and
`C+F(u,−y)=F−G` in characteristic five, by factoring xyu. Thus this is the linear S3 action on both the heads and the tails. For the first sector the shift F has x-order at least 3, hence raw order at least 6, strictly above the tail's 5; analogously for G in the second. In the third sector the actual collapsing tail is A−B+C. Its difference from a−b equals −3xyu³, again of raw order at least 6. Each spectator first tail is shifted by a head polynomial, just translating its generic residue. These changes are triangular with polynomial inverses. They preserve exactly the three raw valuations on the first-two-digit carrier, not the two original degree caps. They supply an equivariant version of the [carry-splitting](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d46fae1d01c58dc33f9fe1e5cd4137ed66875d8b/sources/fermat-witt-three-sector-carry-splitting-pascal-rank.md); replacing one valuation-preserving split by another of this type gives the same dimensions in each repaired tail degree.

For uniqueness within this class, strict inequality in the raw order forces F to be divisible by x³. Write F=a0 x^5+b0 x⁴y+c0 x³y²; s forces G=F(y,x), and the second t equation forces c0=−b0. The first t equation reduces to 2b0=1, hence b0=3. The only freedom is the Frobenius addition a0 x^5, a0 y^5, whose collapsing contribution in the third chart is a0 u^5.

At p=3, valuation preservation forces F=a0 x³+b0 x²y and G=F(y,x). The second t condition gives b0 y²(2x−y)=0, hence b0=0. With only cubic shifts left, F−G=F(x−y,−y) by Frobenius, so the nonzero carry x²y−xy² remains in the first t equation. This is an obstruction to the specified affine shifts, not to any filtered or nonlinear equivalence in characteristic three.

## Representation of the head-product quotient

Let P=xyu. Each transposition multiplies P by −1, so the order-25 → order-75 injection at degree shift 75 is equivariant after twisting the source by sign. The [exact degree comparison and escape-jet theorem](https://github.com/eliottcassidy2000/math/blob/299662cbbbebedad276ba5c9fd074370384cc0ea/research/weil-witt-head-product-transfer-and-six-escape-jets.md) identifies the whole first defect at weight 121 with six jets at repaired tail degree six. At the line u=0 set v=(x+y)/2, collapsing first tail a−b, and spectator first tail (a+b)/2. Its two jets have head powers 23 and 24 and pure sixth power of the collapsing tail. The swap s fixes v and the spectator tail, and negates u and the collapsing tail. Thus these jets have eigenvalues (−1)^(23+6)=−1 and (−1)^(24+6)=+1. The group permutes the three lines, so the quotient is induced from the sum of the sign and trivial characters of the order-two stabilizer. That sum is the stabilizer's regular representation, whose induction is the regular representation of S3. The same statement holds for that repaired tail piece at every higher head degree, by the proved stable jet saturation. It is not a claim about second tails or the cap of any particular invariant representative.

In particular, at weight 121 in this carrier there is an abstract equivariant decomposition
```
V_75(121) = (sign tensor V_25(46)) ⊕ F5[S3].
```
The splitting exists because 6 is invertible; it is not canonical. The quotient itself has the canonical labeled-line jet description. This builds on the [same-vector cap distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/9c707bb5cfe89b3b8ee578d06b884f4a9f666d14/abstract-concepts/witt-order75-weight115-rotated-cap-and-s3-module.md), but does not turn a quotient invariant into an unchanged low-cap lift. Compare the [Frobenius overlap reconstruction](https://github.com/eliottcassidy2000/math/blob/d5ed33074eec8b4869af6bc645ccbd9cc63e42b7/research/weil-witt-aligned-frobenius-cycle-overlaps-exact-distance.md) for stable shared marks, and the [pooled thick-diagonal problem](https://github.com/eliottcassidy2000/math/blob/a2039d2563664b9ae33c03313aa24d10de4a027b/research/weil-witt-pooled-bidegrees-residue-vandermonde.md) for the distinct situation where retaining the original slot bounds forbids this kind of regrading.
