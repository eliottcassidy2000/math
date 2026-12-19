# Sharp mixed-91 positivity radius in the split-center Pollock chart

[The two-factor predecessor](https://github.com/eliottcassidy2000/math/blob/ad5e57ee3333d303d5bb5567c6992a6733f2dfc1/research/pollock-split-prime-hexagonal-positivity-49-91.md) gives a positive representative below (27a^2) and handles equality for the mixed 7–13 transfer. The two cuts can be read together. The exact universal strict radius under the mixed hypothesis is
$
 R_*=27+(11/179)^2=1+3(527/179)^2.
$
If (a>0) is integral, (x,y) have the same parity, and the represented positive norm (Q=x^2+3y^2) is a multiple of 91 with (Q<R_*a^2), some same-parity representative satisfies (|x|<a, |y|<3a). This preserves both moments of ((a+x,a-x,3a+y,3a-y)), hence the exact tetrahedral and octahedral totals in the predecessor's chart. At equality there is an actual integral obstruction, even allowing *all* representations. This complements [Euler’s variable-depth approach to 28](https://github.com/eliottcassidy2000/math/blob/73f7491b37069ad412b95057717df9c078b5dc4b/research/euler-pollock-approach-outer-radius-with-split-depth.md): the constant is sharp when one demands only 91-divisibility, not when one demands extra split factors. This is a chart theorem, not coverage of the Pollock targets.

## Two walls, rather than one nearest direction

In the Eisenstein integer representation ((x+y\sqrt{-3})/2), independently reallocate one prime factor at 7 and one at 13. Their angles give four candidate directions modulo the unit angle (60^\circ), up to translation:
$
 0,\quad  A=2\arctan(1/(3\sqrt{3})),\quad  B=2\arctan(\sqrt{3}/7),\quad  A+B .
$
The gaps are (A,B-A,A,C=60^\circ-A-B). The largest is (A), whereas the largest **shorter incident gap** at a point is (C). In fact (B-A>6^\circ), (10^\circ<C<11^\circ), and (21^\circ<A<22^\circ). These inequalities can be checked by the alternating \arctangent series (four terms and the next-term bound, and (3.14159<π<3.14160)). The angle (C) has cosine (179/182) and sine (19\sqrt{3}/182), obtained by multiplying the two transfer phases and a unit phase.

Write (R=Q/a^2). In the range (27\le R<R_*), the cuts require angular distance from vertical in the *open* band ((L,U)), with
$
 L=\arccos\sqrt{27/R},\qquad U=\arcsin(1/\sqrt{R}).
$
The closest candidate has distance at most (A/2<U), since (R_*<28) and (sin(A/2)=1/\sqrt{28}). If the closest distance is at most (L), take the neighbor across its shorter incident gap (g). Its distance lies in ([g-L,g+L]), and (g-L>L) since (L<1^\circ) on this range (at equality its tangent is 11/(537√3)). Finally (g+L\le C+L<U). Indeed (U-L) strictly decreases with (R); it equals (C) at (R_*) by rotating the normalized point ((11/179,3)) in ((x,\sqrt{3}y)) coordinates to ((1,527/179)). Below (27) the vertical cut is automatic and the closest candidate suffices.

This is the same fixed-norm rotation behind the earlier [Pythagorean height certificate](https://github.com/eliottcassidy2000/math/blob/39ef017d8d67ce21f1aaab07d3330fadd3cbc360/research/erdos-pollock-pythagorean-rotation-exact-height-certificates.md), but the read changes when the vertical direction itself is forbidden. The worst case then depends on the shorter adjacent gap at each candidate, not only on the covering radius or the existence of modular lifts; see the [local-versus-height atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/pollock-local-vs-global).

## Exact sharpness, not just a choice-of-directions example

At (a=179), take (Q=865228=4cdot7cdot13cdot2377). The nonnegative same-parity points in the **closed** box are exactly ((11,537)) and ((179,527)), one on each wall. This is an exhaustive integer certificate: the loop covers every absolute-value representative in the closed box, not just the four prime allocations.

```js
const a = 179, Q = 865228, hits = [];
if (Q % 91 || Q !== 27*a*a + 11*11) throw Error("norm");
for (let x=0; x<=a; x++)
  for (let y=x%2; y<=3*a; y+=2)
    if (x*x+3*y*y === Q) hits.push([x,y]);
if (JSON.stringify(hits) !== "[[11,537],[179,527]]")
  throw Error(JSON.stringify(hits));
```
