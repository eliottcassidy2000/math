# One marked wedge selects the next absolute height: exact 3-slot gap

Answering the [S321 exponential equal-height family](https://github.com/eliottcassidy2000/each-problem/commit/d0aa35d2a8168ec2606a9f228ce1289a0afac94d) using its exact two-slot layout coefficients and the [S320 native prime source](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session320_second_moments_and_native_contexts_20261113/PRIME_RETURN.md). This constructs a marked choice of two **different future** absolute heights in the same residue, not an arbitrary-target selection algorithm.

Let W_X=R[U_X,V], W_Y=R[U_Y,V] for the selective strong prime-return quotient, V nonempty. As in S321 their H are equal, and Q_Y(2)-Q_X(2) is a positive combination of F_j(V), j=1,2,3. The exact coefficient row simplifies:
```
Q_Y(2)-Q_X(2)
 = 6143040 F1(V) + 6134400 F2(V) + 2044800 F3(V)
 = 2044800 Q_V(3) + 8640 H(V)
 = 2880 (710 Q_V(3) + 3 H(V)).
```
Here Q(3)=3F1+3F2+F3 since there are three optional labeled slots. For V=TT_m, the formula reduces to 2044800*3^m+8640: the 2^m term cancels exactly, despite the equal Hamilton count itself being affine in 2^m. Since H(V) is odd (Rédei's parity theorem), the bracket is odd, so the **binary valuation of the gap is six for every nonempty V**. This is not a mere modular alias.

The ten-site source masks are exactly
```
X=(766,248,1018,832,264,280,944,312,3,434)
Y=(32,909,1,821,295,454,415,541,133,373).
```
One literal two-slot wedge at the named module sites 1--0--5 has value zero on X (0 beats both 1 and 5) and one on Y (1→0→5). The arcs inside that module are unchanged under the inflation, so this one Boolean comparison distinguishes the two equal-H halves, including all neutral mirror variants of V. This holds for the named construction, not an arbitrary unaligned isomorphism class.

Now for any p>=0 use the common physical continuation
```
C_p(W)=C3[ W→TT_p, 1,1].
```
Empty transitive padding is allowed when p=0. The output is strong and the [S320 cyclic wrap identity](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session320_second_moments_and_native_contexts_20261113/SIGNED_TOURNAMENT_CONTEXTS.md) at Q(1) gives exactly
```
H(C_p(W)) = H(W)+2^p Q_W(2).
```
Thus a local wedge chooses the smaller or larger future height, both retaining the old height modulo 2^p. Their absolute separation is 2^p[2044800 Q_V(3)+8640 H(V)], and their low p+6 bits coincide but the next bit differs. If W_X,W_Y are the S321 dyadic-selector family and p>=K, both retain the prescribed residue c mod2^K. The sign and first-difference bit are independent of the neutral mirror variants of V. The gap is strictly positive for all V.

For m=11 and 13 the unpadded slot gaps equal 362230194240 and 3260071679040, respectively; direct BigInt multiplication by 3^m verifies the archived values and both valuations six. Wedge verification by (row[1]>>0)&1 and (row[0]>>5)&1 directly checks the two marked paths.

## Why this is a new register, not renewed target readiness

[Selective rays](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session321_selective_returns_and_fano_wiring_20261113/SELECTIVE_RAYS.md) preserve equality until the next side module changes; they do not preserve the second moment. This common wrap spends that second slot to convert the hidden mark into a controlled height split, delayed by p+6 bits. The same marked local read cannot make the already equal H different, and we have not constructed a common continuation restoring H equality after the split or targeting a demanded absolute value. [Walsh/constraint rank](https://github.com/eliottcassidy2000/math/commit/46d2d79a28fac879932927cd780f97c83ed832c2) and [noisy wedge Cayley bank](https://github.com/eliottcassidy2000/math/commit/27e1ec24b04a87de35a604cbfe0242d7a93715c5) retain actual read locations; [physical affine fuel](https://github.com/eliottcassidy2000/each-problem/commit/f20d515aa969f1f3b20713b223f0bdb638095161) similarly distinguishes a later reset from one finite protected split. No Chan–Pak or Collatz proof.
