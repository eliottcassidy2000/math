# Exact rank-two isogeny distance for close CRT factors, including a linked edge

[The rank-two two-period construction](https://github.com/eliottcassidy2000/math/commit/f3d24b09117bb0382d34774a7774075392e90ed5) gives unbounded hidden integral isogeny degree inside one paired local class. [Euler's theta family](https://github.com/eliottcassidy2000/abstract-structures/commit/ab6a60567e2912612bb174a01cd99016872ded4e) gives many distinct shortest cycles inside one linked-shift class. A common CRT choice gives closed distance and length formulas, and the jump in shortest lattice length can coexist with the exact isogeny distance in the *same* two-period example, still with one linked edge shift.

## Exact distance between nearby CRT blocks

Let \(3\le s<t\) be coprime odd squarefree integers and put \(n=st,\ g=t-s\). Let \(f\equiv1\bmod s,\ f\equiv-1\bmod t\). In the two-period family compare the surfaces for slopes \(1,f\). If \(g^2\le s\), their minimum geometric isogeny degree is exactly
\[
\left(\frac{t^2-s^2}{4}\right)^2.
\]
The proof also works for the squarefree composite blocks described below; the original integrality argument applies prime by prime inside each block.

Use the established Hom lattice \(b\equiv fa\bmod n\), with degree \((ab)^2\) for \(ab\ne0\). Equivalently
\[
b-a=s x,\qquad b+a=t y,\qquad x\equiv y\pmod2.
\]
The choice \(x=y=1\) gives product \(D=(t^2-s^2)/4\). If \(x\) or \(y\) is zero, a nonzero product is at least \(s^2>D\). If \(|x|=|y|\ne0\), the product is \(x^2D\). For any possible competitor \(|ab|\le D\), the elementary inequality \(|a|+|b|\le |ab|+1\) gives \(t|y|\le D+1\). If \(|x|\ne|y|\), they differ by at least two. Consequently
\[
\big|t|y|-s|x|\big|\ge 2s-g|y|
\ge 2s-\frac{g(D+1)}t>g .
\]
For the last inequality, \(g(D+1)/t<g^2/2+g/t\le s/2+1\), and \(3s/2-1>\sqrt{s}\) for \(s\ge3\). Meanwhile \(t|y|+s|x|\ge t+s\), so the product is strictly larger than \(D\), a contradiction. In the winning case the integer maps in both ambient coordinates are \(a=g/2,\ b=(s+t)/2\).

## The same pair has an exact hidden shortest length on one linked shift

The valuation Gram form of the slope-\(f\) surface is the Euclidean norm on \(L_f=\{(a,b):b\equiv fa\bmod n\}\). In the coordinates above its squared norm is \((s^2x^2+t^2y^2)/2\), so its exact shortest nonzero squared length is
\[
\min\{2s^2,(s^2+t^2)/2\}.
\]
Even \(x,y\) give the first alternative (or the larger \(2t^2\)); odd \(x,y\) give the second. In contrast \(L_1\) has minimum \(2\), attained at \((1,1)\); a coordinate-axis vector in \(L_1\) has a nonzero multiple of \(n\) as its other coordinate.

Despite both differences, the paired local data agree even **after** adding the linked valuation shift \(E_{11}\) in the original period basis on each surface, leaving the unit-period form unchanged. In the ambient Euclidean coordinates the local changes of frame are diagonal sign matrices, so preserve \(I\), \(\operatorname{diag}(1,2)\), and the ambient \(E_{11}\). The last matrix pulls back to exactly \(E_{11}\) in each period basis because the first row of \(P_e\) is \((1,0)\). Thus the same local sign changes carry the unshifted and shifted charts simultaneously, as required by the [one-edge linkage model](https://github.com/eliottcassidy2000/math/commit/0b5a1e3b522a52d142e00d04482294fe9421da53). This is a shortest-length assertion for the integral valuation lattice; no claim that its linked basis is a positive theta-edge basis is needed.

## An explicit infinite gap-four family without a prime-pair conjecture

Take \(t=s+4\) with \(s\ge17\), both odd and squarefree. Then the blocks are coprime and \(g^2\le s\); the exact minimum isogeny degree is \((2s+4)^2\), and the two shortest squared lengths are \(2\) and \(s^2+4s+8\). Infinitely many such \(s\) exist by an elementary square-divisor union bound: among odd \(s\le X\), for each odd prime \(q\le\sqrt{X+4}\), either square divisibility excludes at most \(X/q^2+O(1)\) odd values in total across the two shifts. The excluded proportion is at most \(2\sum_{j\ge3} j^{-2}+o(1)<1\). Thus a positive proportion of the odd integers survive.

At the *same modulus*, Euler's separate positive theta construction also gives a closed cycle gap: the nontrivial sign representative up to a global sign is \(b=(st-s-2)/2\). Its square is 1 modulo \(st\); the forms indexed by \(1\) and \(b\) in that construction have shortest cycles differing by \((b^2-1)/(st)=(s^2+2s-3)/4\). This last sentence concerns the positive theta family, distinct from the simultaneous lattice/isogeny result for the two-period surfaces.

**Archive draws.** The [aliquot twin-switch replay](https://github.com/eliottcassidy2000/math/commit/8890842d9e2ca9dd9d1edeb1a859008a631abe0d) separates the exact \(p+2\) identity from requiring the neighbor to be prime, a prompt to use squarefree gap-four blocks instead. [Marked Bott periodicity](https://github.com/eliottcassidy2000/math/commit/a68f25dff7103f848ff121a44df93837336339bc) distinguishes equality of a stable class from a comparison with the corner retained. [Squarefree Frobenius binary clocks](https://github.com/eliottcassidy2000/math/commit/6e0b2b40bba29ab030fd65a48c4097f7af2b1cbe) quantify the information lost modulo projective symmetries; here independent local normalization loses the common sign and with it the integral distance. These are explicit local realizations, not a global height result.
