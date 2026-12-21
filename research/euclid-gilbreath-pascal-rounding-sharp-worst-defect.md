# Sharp worst-case loss from rounding a Gilbreath Pascal lift

[Riemann's syndrome correction](https://github.com/eliottcassidy2000/math/blob/508c168ac17de4096facc96c2d4a1c45342f36f7/research/riemann-gilbreath-pascal-lift-exact-syndrome-mass.md) prices the constraints missing from power-of-two rounding. [Shannon's paired min-plus recursion](https://github.com/eliottcassidy2000/math/blob/84e1725f5210fa76e3d160ce8b5b56ecb39a0927/research/shannon-gilbreath-all-pascal-phase-minplus-32-step-rectangles.md) computes the pointwise minimum. Here the question is different: **how far can the rounded answer be from the exact answer, even under the worst old parity word?**

Let j be the layer count, Q the least power of two >=j, h=Q−j>0, N=L+j the lifted length, and assume L>=h. If **N is a multiple of Q**, the sharp maximum (over all old words of length L) of exact minimum minus rounded minimum is
```
(N/Q) · 2^floor(log2 h).
```
When h=0 there is no loss. For j=3 this gives floor(N/4) on complete periods, recovering the one-check phenomenon; for j=9 (Q=16,h=7) the maximum is N/4, and it is attained with rounded minimum zero. Large rounding errors are therefore not peculiar to one omitted check.

## The missing syndrome lives on a smaller circle

Put R=2^ceil(log2 h). Write S for forward shift. Given two rounded lifts of the same old word, their difference is a Q-periodic phase f on the common interval. In characteristic two,
```
(1+S)^j = (1+S)^(R−h) · sum_(r=0)^(Q/R−1) S^(rR).
```
Thus only the XOR of the phase bits in each residue class mod R affects the missing syndrome. Write that R-bit word as z. If phase bit i costs c_i to flip from the cheap rounded solution, the price of z_r=1 is exactly w_r=min_{i≡r mod R} c_i: one cheapest flip attains it, and extra flips cannot lower it. The residual equations are the first h entries of (1+S)^(R−h)z. They have rank h, by the last tap with no wrap in these h entries. Later discrepancy entries follow from their h initial entries because their h-th difference is zero.

## Worst syndrome = covering radius

If N=MQ, all chain costs are at most M. The unweighted code C of homogeneous length-R residual phases is the kernel of the first h residual equations and has dimension k=R−h. The worst correction in weights bounded by M is at most M times its unweighted covering radius (maximum distance of a word to the code). Every residual syndrome is achievable with rounded cost zero and all costs exactly M: choose the old word satisfying (1+S)^h d=0 with arbitrary prescribed first h bits. Then the rounded equations are identically zero and zero is the cheapest lift.

If h=R, the code is zero and its radius is R. Otherwise 0<k<R/2. The homogeneous recurrence forces its words to consist of two identical halves: (1+S)^k z=0 extends uniquely from k bits, and raising to the next dyadic power at most R/2 gives period dividing R/2. The code contains zero and all ones, so every word lies within R/2. A word with complementary halves has distance exactly R/2 to every codeword. This proves the sharp formula.

For general N, if h is a power of two the same argument with a zero residual code gives the exact maximum sum_r min_{i≡r mod R} length(chain_i). For other h, let W_r be that minimum length. The worst additive loss lies between sum_{r<R/2} min(W_r,W_(r+R/2)) and floor(sum_r W_r/2), by complementary-half targets and the zero/all-ones codewords respectively. Both coincide on full periods.

I checked the projected solution against brute-force minimum-weight lifts on 2,928 small binary boards. This is a binary-phase result on a common interval, not an assertion that its worst syndromes occur in actual prime-gap data.
