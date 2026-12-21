# Exact rounding of the near-center bonus-simplex staircase

**PROVED (finite bonus-simplex model).** Let \(L=2b+\epsilon\), \(\epsilon=0,1\), and \(d\) be the dimension. The last positive split is the maximizer of the coexistence bonus in the [single-turn comparator](https://github.com/eliottcassidy2000/abstract-structures/blob/bfdf6235ba6cb3366d16c765d0ff9fa98fe16f73/concepts/marked-path-jet-comparison/gilbreath-bonus-simplex-exact-single-turn.md). For all sufficiently large \(d\), uniformly for integers \(0\le j\le 2^{d/2}\), the first half-width \(b\) (among \(b\ge j+2\)) for which this split is strictly farther than \(j\) below the center is
\[
 B_j=(\epsilon+2j+1)2^d-
 \left\lfloor(d+1)(d+4)/4+\epsilon(1+d/2)+j(d+1)\right\rfloor.
\]
There is no adjacent tie at this step. This extends [the first-step exact law](https://github.com/eliottcassidy2000/math/blob/a7467c8a4a10d3b32066a7f8aadce0a66094349b/research/euclid-gilbreath-bonus-simplex-sharp-center-loss-parity.md) to exponentially many steps at each large dimension; it is not a comparison at a fixed palette bonus.

## Integer crossing

Put \(v=b-j,\ z=b+\epsilon+j,\ T(n)=\binom{n+d}{d}\), \(p=\epsilon+2j+1,\ c=\epsilon+j+d+1\), and \(A=(b+c)T(z)/T(L)\). The neighboring difference between \(v-1\) and \(v\) has sign
\[
 F(b)=A(b)-(v+d)/T(v)-p
\]
by the cited comparator. Its single turn in the split variable turns \(F>0\) into the strict assertion about the last split. To control width, let \(a_i=\epsilon+2j+i,\ k_i=\epsilon+i\) for \(1\le i\le d\). Then
\[
 2^d A=(b+c)\prod_{i=1}^d\left(1+\frac{a_i}{2b+k_i}\right).
\]
The logarithmic derivative multiplied by \(b+c\) is \(1-\sum_i a_i(b+c)/((b+\epsilon+j+i)(2b+k_i))\), strictly increasing, since \(c\ge\epsilon+j+i\). Thus \(A\) has at most one turn, a minimum. At \(b=j+2\), its value is \(L(L-1)/(L+d)< L-3=p\) for \(d\ge9\); the inequality is \(2L<d(L-3)\) with \(L\ge4\). Also \((v+d)/T(v)\) decreases.

Let \(S=\sum_i a_i\) and \(D_0=c+S/2\); expansion gives the constant inside the floor. At either \(b=B_j-1\) or \(B_j\) we have \(b\asymp (j+1)2^d\), \(v\ge b/2\), \(c/b=o(1)\), and \(S/b=o(1)\), all uniformly in the stated window. Expanding with a positive exponential upper bound and retaining linear terms for a lower bound gives
\[
 \frac{cS}{8b}\ \le\ 2^d A-(b+D_0)\
 \le O\big((cS+S^2)/b\big)=o(1).
\]
For the lower bound, use \(a_i/(2b+k_i)\ge a_i/(2b)-a_i k_i/(4b^2)\) and \(k_i\le c\). For the upper bound use \(e^x\le1+x+x^2\) at \(x=S/(2b)\). Uniformity follows from \((cS+S^2)/b=O(d^2(d+j)^2/((j+1)2^d))=O(d^4/2^d+d^2 2^{-d/2})\). The lower bound dominates the subtracted \(2^d(v+d)/T(v)\le2^d d^d(b/2)^{1-d}\) uniformly.

At \(B_j-1\), \(b+D_0\) undershoots \(p2^d\) by at least \(1/2\), while the positive correction is \(o(1)\). At \(B_j\) the linear term reaches or exceeds \(p2^d\), and the positive correction dominates the subtraction even if the linear term is exactly equal. Thus \(A<p\) from the starting width through \(B_j-1\), and \(F>0\) from \(B_j\) onwards: \(A\) is already increasing there. This proves the threshold and strictness.

## Checks

At dimension 11, the full-width thresholds for \(j=0,1,2,3\) are \(4006,12174,20342,28510\) (even) and \(8091,16259,24427,32595\) (odd). Integer endpoint checks for \(11\le d\le35,\ 0\le j\le 2^{\min(\lfloor d/2\rfloor,7)}\) agree in 5,993 cases; the nine exceptions are dimension 11, odd widths, \(24\le j\le32\), where \(B_j-1\) already favors the farther split. The large-dimension qualifier is necessary for the uniform claim in this form. These are threshold statements for the finite bonus simplex, not a prime realization or Gilbreath proof.
