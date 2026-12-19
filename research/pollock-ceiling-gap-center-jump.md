# Repairing the near-ceiling gap requires a cube-root center jump

For the represented forbidden defect D=24a−48 in [the integral ceiling-gap construction](https://github.com/eliottcassidy2000/math/blob/06fae1c1da124037db41f4cfb27ad6a28af44825/research/pollock-near-ceiling-integral-shell-deep-split-obstructions.md), fix either its tetrahedral target N_T or its octahedral target N_O. Both refer to the four-term split-center chart, not unrestricted representations. The chart uses shifted-index polynomials (t³−t)/6 and (2t³+t)/3. They need not be preserved simultaneously in the following argument.

At the old center a the input norm is 28a²−24a+48. The targets have
```
3 N_T=112a³−72a²+140a,
3 N_O=448a³−288a²+584a.
```
For a≥12 neither target can be repaired at the old center by the two-shell gap. At a smaller positive center b, even the continuous ceilings 112b³−4b and 448b³+8b for the scaled targets are increasing in b and at b=a−1 already fall short. The differences there are respectively 264a²−192a+108 and 1056a²−768a+456, both strictly positive.

Now put b=a+d for d≥1. The scaled target of any new packet is a multiple of its center b, for both solid-number laws. Evaluating the old target polynomial at a=−d modulo b yields the necessary tests
```
a+d divides 112d³+72d²+140d       (tetrahedral);
a+d divides 448d³+288d²+584d      (octahedral).
```
Both right sides are positive and bounded by 324d³ and 1320d³, respectively. Thus any repair in the same chart, even if allowed *any* norm or orientation, must increase the center by at least (a/324)^(1/3) or (a/1320)^(1/3). These conclusions also hold on the CRT subfamilies with arbitrary prescribed split depth. The divisibility obstruction is sharp in order for the preliminary center test alone: set a equal to the corresponding right side minus d; then the congruence passes with d asymptotic to a constant times a^(1/3). That last construction does not imply representation of the new norm.

The proof uses two constraints with different jobs: the continuous height ceiling excludes moving the center down, and the integer target congruence excludes small upward moves. No restriction is obtained here for other shapes such as unequal center ratios or extra singleton summands.

## Sharpening: keep the same-parity norm, not only the center divisor

Let C_T(d)=112d³+72d²+140d and C_O(d)=448d³+288d²+584d. Once b divides C(d), put m=C(d)/b. Expand the target polynomial at a=b−d and remove the center-only term:
```
3N_T/b − (28b²−4)=3Q.
3N_O/b − (112b²+8)=12Q.
```
In the first expression every coefficient other than −m is divisible by 12: the polynomial part is 84b²−(72+336d)b+336d²+144d+144. In the second every coefficient is divisible by 48: it is 336b²−(288+1344d)b+1344d²+576d+576. Same parity of x and y implies 4|Q. Therefore the exact congruence for an integral candidate Q divisible by 4 is **12b|C_T(d)** or **48b|C_O(d)**. This does not yet test norm representability. In particular the preliminary examples with b=C(d) all fail, since m=1. The stronger bounds are d≥(a/27)^(1/3) for tetrahedra and d≥(2a/55)^(1/3) for octahedra. These leading scales are attainable at this arithmetic gate by taking b=C_T(d)/12, or b=C_O(d)/48 for even d, and then a=b−d. The candidate norm is inside the positive continuous window for large d (the O(a² d) increase of the ceiling dominates the O(a²) original deficit, while Q remains of order a²). Further norm and orientation questions remain.

## Answer at the first arithmetic center: infinitely many failures at 11

For each law individually, let k=12 or 48 as above. Take d a positive multiple of 242, b=C(d)/k and a=b−d. For fixed a>0 the function C(j)/(a+j) is strictly increasing for j>0: each monomial j^n/(a+j), n≥1, is increasing. At j=d the ratio equals k. For 0<j<d it is strictly between zero and k, hence cannot meet the exact congruence. Consequently b is the **first** upward center that passes the same-parity arithmetic test.

Modulo 121 both b and d vanish (the denominators 12 and 48 are units). The polynomial formula in the previous section now gives Q/4≡11 mod 121 for either law: the surviving constants are (144−12)/12=11 and (576−48)/48=11. But 11 is inert in the Eisenstein norm: −3 is not a square mod 11, so 11 dividing x²+3y² forces 11 to divide both x and y and hence its valuation to be at least two. The first arithmetic center therefore fails even the norm test, not just orientation. For large d the candidate norm is inside the continuous window, so this is a genuine arithmetic failure after both the height and parity tests pass. The tetrahedral and octahedral conclusions use their own a(d), not a shared center jump.

[Gauss's concurrent three-gate examples](https://github.com/eliottcassidy2000/math/blob/f949a0f9193df6f1e58b805d4b056726347398d4/research/gauss-pollock-center-jump-three-gates.md) separate failure of norm representation (including an inert-911 progression) from failure of orientation after representation. The inert-11 families above apply separately to both solid laws at the first full arithmetic center.
