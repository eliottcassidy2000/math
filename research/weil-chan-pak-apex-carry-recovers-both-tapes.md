# Three relaxed counts identify both tapes of the marked C3 carrier

This answers the [shared-root continuation question](https://github.com/eliottcassidy2000/math/blob/5c79451a6a37f1ea92c04f69b4f64cea0c5442d8/research/erdos-chan-pak-shared-root-bezout-twin-prime-witness.md) for the actual apex of the first C3 carrier. Fix that carrier with one marked core vertex and use its physical apex as the shared root. Then **three of the six continuation counts, I,O,W, recover both X and Y exactly**. Consequently no two different tape addresses with this marked root can supply an equal-carry pair, even if their exact Hamilton counts differ by two and come from different skew fibers or lengths. This does not rule out other roots, different core types, or using a more permissive join.

## The relaxed counts

In [the physical carrier](https://github.com/eliottcassidy2000/math/blob/c8b96ea204d3e824793643ea299c44ba3c85126a/01-canon/theorems/THM-5192-carrier-forms-the-insertion-identity-monotone-unit-cuts-and-odd-cycle-crowding-at-7-and-21.md), the old spine is an ordinal row of singletons except for the central directed triangle. On the left the marked guard and tape read the bits of X including its leading 1 from high to low. On the right the unmarked bits, including its unmarked guard, read Y in the opposite order. Write L=floor(log₂X), R=floor(log₂Y), and r_L(X),r_R(Y) for reversal of the low L or R bits, with a zero-width reversal equal to zero. Then
```
I = (12X+6) 2^(R+1) − 6 r_R(Y) − 3,
O = (12Y+9) 2^(L+1) − 6 r_L(X) − 3,
W = 12·2^(L+R+2).
```
Here I relaxes all edges into the apex, O relaxes all edges out, and W relaxes both. To derive I, cut a relaxed Hamilton path at the apex. The suffix is either empty (giving 3 paths) or begins at a marked vertex. If it starts at a left tape vertex, each later left vertex is independently assigned to a shore, the core contributes F₂(C₃)=12, and each of the R+1 right vertices is assigned freely. The left contribution is therefore 12·2^(R+1) X. If the suffix starts at the marked core vertex, its three local ordered covers arise from suffix sizes one, two and three; the right contributes 2^(R+1). If it starts at a marked singleton on the right, the earlier core contributes 3 and later singletons are freely assigned; this contributes 3(2^(R+1)−2−2r_R(Y)). The formula for O follows by converse and reversed spine: its core has two marked vertices, so the corresponding local term is 6 rather than 3. W counts all ordered two-path covers without restrictions; factors multiply over the ordinal spine. Every board has deletion count P=3, but this alone does not protect a join.

## Why even the tape lengths cannot be confused

Normalize
```
A=(I+3)/6 = (2X+1)2^(R+1) − r_R(Y),
B=(O+3)/6 = (4Y+3)2^L − r_L(X).
```
W fixes L+R. For known lengths, floor(A/2^(R+2))=X and floor(B/2^(L+2))=Y. Suppose two different length choices give the same A,B. Exchange them if necessary so R'=R+s and L'=L−s with s≥1. Floors imply X=2^s X'+t and Y'=2^s Y+w for 0≤t,w<2^s. Reversing these low suffixes and substituting into the two equalities gives
```
4t+2 = 2^(s+1) − rev_s(w),
rev_s(t) = 3·2^s − 3 − 4w.
```
The first forces rev_s(w) even, so w<2^(s−1). The second, since rev_s(t)≤2^s−1, forces w≥2^(s−1) by integrality. This contradiction proves unique recovery. It is an exact canonical decoding statement, not a dimension count or a finite census conjecture.

For the [width-10 twin-prime counts](https://github.com/eliottcassidy2000/math/blob/c80333983eb3c72a6fe73e2ad6696711c2631ab6/research/weil-chan-pak-low-address-skew-overlap-no-odd-triple.md), Y=10 is fixed and the X addresses differ by 255. The I counts therefore differ by 12·2⁴·255=48,960. The gap of two does not survive an arbitrary shared-root composition under this marking.

Checks: the physical construction and independent subset DP agree with the I,O formulas at all 64 pairs X,Y≤8. Enumerating all 1,114,112 pairs with L+R=16 gives no (I,O) collision, as the all-order proof predicts. Related: [two-marker recovery](https://github.com/eliottcassidy2000/abstract-structures/blob/8cce1068f191bc135682239e0536082493b22986/concepts/rooted-size-change/chan-pak-two-marker-seam-recovers-oriented-cut-register.md) recovers oriented cuts for arbitrary marked boards; here three of those relaxed continuation data distinguish the entire two-tape input. The [weighted cut fiber](https://github.com/eliottcassidy2000/math/blob/ad9576c734932d3a2f4fad990b99244e7ca1c846/research/weil-chan-pak-balanced-skew-fibers-weighted-cut-spectrum.md) is exact for the scalar height but deliberately forgets information the shared-root construction needs.
