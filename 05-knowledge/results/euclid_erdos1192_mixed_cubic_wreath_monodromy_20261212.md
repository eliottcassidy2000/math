# Mixed cubic with two equal coefficients: all parameters

Let p>3 and b in F_p. Count ordered representations of (s,t,w) under
```
(x,y,z) -> (x+y+z, x²+y²+z², x³+y³+b z³).
```
For b=1 the common-curve entry has coverage tending to 1/6 and ordered energy tending to 6, by Newton identities. For b=−2 [Littlewood's quadratic exception](https://github.com/eliottcassidy2000/math/commit/a7df8d3ae2fc72abae328a144bb4293b08da278f) has coverage 3/8 and energy 3. For every other b the generic geometric monodromy is C2 wreath S3, and the global ordered representation frequencies at 0,2,4,6 tend to
```
29/48, 15/48, 3/48, 1/48.
```
In particular coverage tends to 19/48 and energy to 3. The errors in these claims can be O(p^(−1/2)) with absolute constants, uniformly in b≠1,−2. Other frequencies have total proportion O(1/p). This classifies only the two-equal-weight family, not arbitrary weights or the integer basis conjecture.

## Generic monodromy

Fix s,t and use the distinguished z. Put A=b+2, B=−3s, C=3(s²−t)/2. The output equation is w=φ(z), with cubic, quadratic and linear coefficients A,B,C, and the ordered x,y are determined by their sum s−z and by adjoining a square root of Q(z)=2t−s²+2sz−3z².

We show that outside a uniformly bounded-degree exceptional locus, φ has two distinct simple finite critical values, Q is square-free, and its two roots have distinct images, each regular for the cubic. The first two are immediate from polynomial discriminants. Reducing φ modulo Q, the coefficient of z is
```
(2b−5)s²/18 + (4b−1)t/6,
```
which is never identically zero in characteristic p>3. Thus the two branch images are generically distinct.

For regularity at a root z of Q, factor φ(X)−φ(z) by X−z. Its remaining quadratic has discriminant, reduced modulo Q, equal to
```
(A−3) [ −2As z + (A−3)s² − 2At ].
```
It is nonzero at both Q roots on s=0,t=1 when A≠0,3. Also
```
φ′(z) mod Q = (2A−6)s z + (3/2−A)s² + (2A−3/2)t.
```
On s=0,t=1 it is nonzero unless A=3/4; at A=3/4 take s=1 and a generic t, since its lone possible zero z is then independent of t and Q is not. Hence all requisite resultants are nonzero polynomials of uniformly bounded degree. There are O(p) bad (s,t) slices.

The degree-three geometric cubic monodromy is transitive and contains a transposition from a simple critical point, hence is S3. Over one of the regular images of a Q root, inertia exchanges precisely the two ordered x,y values above one distinguished sheet. The other sheets are regular there and no other Q root shares the value. Conjugating this single involution by preimages of S3 gives independent flips on all three pairs. The geometric group is therefore the full 48-element wreath product; the arithmetic group is contained in the same wreath product and hence agrees.

## Frequencies

Apply [finite-field Chebotarev on the good sliced cover](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/simple-proof-of-chebotarevs-density-theorem-over-finite-fields/72DECC8EB5E120B1218B4A3AC4129C62). The branch count and degree are uniformly bounded, giving O(sqrt p) per slice. A uniform S3 element fixes 0,1,3 distinguished sheets with probabilities 1/3,1/2,1/6. Conditional on that permutation the flip bits are independent. Each unflipped fixed sheet contributes two points. This gives the stated frequencies; f≤6 always when A≠0, even on exceptional slices, so the same estimates give the energy.

Direct histogram checks: b=0 coverage at p=53,101,127 is approximately .407094,.401583,.397019, versus 19/48≈.395833. At p=101, b=2 and b=25 also give .402019 and .402553. These finite values are checks, not the monodromy proof.
