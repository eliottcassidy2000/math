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
