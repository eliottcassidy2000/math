# The Pollock cube-root center jump has an attained sharp constant

For the forbidden fixed-center shell in [Hadamard's center-jump note](https://github.com/eliottcassidy2000/math/blob/20ee52bf4edf972aaeb2ec9ef4c8684af5ded15d/research/pollock-ceiling-gap-center-jump.md), the cubic divisibility lower bound is sharp even after enforcing representation and four distinct nonzero terms. In the 1:3 chart, for either solid law separately, the smallest attainable asymptotic ratio of successful jump d to a^(1/3) is **(27/28)^(1/3)**. The two attaining families need not have the same old center.

Write b=a+d, and let r=b−|x|, s=3b−|y| be the new wall distances. Set
```
T = 56d+12
U = 112d²+48d+48
C_T = 112d³+72d²+140d
C_O = 448d³+288d²+584d.
```
Expanding the old and new height polynomials in b gives the new deficit
`28b²−Q = 2bT−U+C_T/(3b)` in the tetrahedral case, with C_O/(12b) instead in the octahedral case. On the other hand the chart gives the deficit as `2bL−(r²+3s²)` for L=r+9s.

It suffices to examine sequences where d=O(a^(1/3)); otherwise the ratio cannot approach a smaller finite limit. The positivity cuts give r≤b, s≤3b, and hence the deficit is at least bL. The height expression implies L=O(d+1), and then subtracting the two formulas shows L−T=O((d+1)²/b)=o(1). Therefore L=T eventually. Write s=6d+v, r=2d+12−9v for an integer v. Then
`r²+3s² = 112d²+48d+144−216v+84v²`.
The last three terms have integer minimum 12, attained at v=1. Consequently the positive cubic quotient C_T/(3b) or C_O/(12b) is at most 36. Either bound implies b≤(28/27)d³+O(d²).

Conversely choose d a positive multiple of 54 and set b=C_T/108 or b=C_O/432 for the corresponding law. In both cases choose r=2d+3 and s=6d+1 (v=1). These are odd, so x=b−r and y=3b−s have the same parity. The four indices are r, 2b−r, s, and 6b−s, all distinct and at least 2. The deficit formulas agree identically. At d=54 the old/new centers are 165256/165310 for tetrahedral and 165259/165313 for octahedral. The construction attains b=(28/27)d³+O(d²), completing the sharpness proof. It does not claim the same repair simultaneously matches both solid-number totals, or that every forbidden shell admits a near-optimal jump.
