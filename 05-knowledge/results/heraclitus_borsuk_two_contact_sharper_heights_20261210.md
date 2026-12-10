# The two-contact Borsuk witness can have deficit mass 81/250

In the [tetrahedral two-contact setup](https://github.com/eliottcassidy2000/math/commit/fcf8d21373f8d2f565d7bbbe9216fc6556c0290d), five parts of squared diameter at most \(9999/10000\) suffice if the set has a witness of deficit mass at most \(81/250=0.324\). This improves the [previous \(9/40\) witness bound](https://github.com/eliottcassidy2000/math/commit/693afcf68665c3d9892b03dc00470ce71be02a21). It uses that the positive point in an opposite-sign anchor pair is **outside the cap**, so its height is substantially less than the apex height. It does not remove the witness hypothesis or settle Borsuk in dimension four.

## The cap and both height bounds

Use the same centered tetrahedron and deficits \(\delta_i=1-|x-v_i|^2\), mass \(s=\sum\delta_i\), and normal height \(z\). At most two deficits are nonzero. Write
\[
 \begin{aligned}
 L(t)^2&=(5-2t-3t^2)/8 &&(0\le t\le1),\\
 U(t)^2&=(5-2t-t^2)/8 &&(0\le t\le\sqrt6-1).
 \end{aligned}
\]
The tight-frame identities from the original note give \(L(s)^2\le z^2\) where the lower bound is defined, and \(z^2\le U(s)^2\) for all actual masses: use \(\|\delta\|^2\le s^2\) and \(\|\delta\|^2\ge s^2/2\), respectively. The latter also proves the stated mass ceiling. Let \(A=81/250\), \(b=477/500\); use the cap of masses at most \(b\) as one color and the largest-deficit anchor colors for everything else.

Choose a witness of mass \(a\le A\) and orient its height \(z_0>0\). A negative point with mass \(t\) and height \(w<0\) must satisfy
\[
 2z_0|w|
 \le \delta_0\cdot\epsilon+(1-a)(t-1)/4 .
\]
If \(t\le b\), the right side is at most \(Ab-(1-A)(1-b)/4=0.301322\), using \(\delta_0\cdot\epsilon\le a t\). The left side is at least \(2L(A)L(b)\), strictly larger: the respective squares are \(0.091250947684>0.090794947684\), exact finite decimals. Thus the cap lies on the positive side (zero height is impossible there). For two cap points put \(P=\sqrt{(1-s)(1-t)}\). The exact distance identity gives a squared distance at most \(1+P^2/4-5P/4\le1-P\le b\).

## Anchor colors with opposite signs

In an anchor color the shared largest deficits contribute at least \(st/4\). For an opposite-sign pair let the positive point have mass \(s>b\), and set \(R=z/z_0\). Crucially, \(z^2\le U(b)^2\) because this point is outside the cap, so
\[
 0\le R\le U(b)/L(A)<1471/2000<1.
\]
For the exact rational check, \(U(b)^2=0.2727355\) and \((1471/2000)^2 L(A)^2=0.2729869347985\).

The negative-point witness bound and \(\delta_0\cdot\epsilon\le a\min(1,t)\) give
\[
 |x-y|^2\le 1-s/4+a R\min(1,t)
                  +\big(R(1-a)-1\big)(t-1)/4.
\]
The same witness bound, whose left side is nonnegative, imposes \(t\ge t_0=(1-a)/(1+3a)\), because \(\delta_0\cdot\epsilon\le at\). For \(t\ge1\) the last display is nonincreasing in \(t\). On the interval \([t_0,1]\) it is affine; hence it suffices to check \(t=1\) and \(t=t_0\). At \(t=1\) it is at most \(1-b/4+A(1471/2000)=0.999802\). At \(t=t_0\) the witness-dependent bracket cancels exactly, giving \(1-s/4+(1-t_0)/4\); here \(t_0\ge169/493>1-b\), and the bound is below \(0.93\). Same-sign anchor pairs have squared distance at most \(1-(2b-1)/4\), and the cap was already treated. Taking the largest of these bounds proves the claim, with a strict uniform gap.

As in the original result, compactness transfers any slightly weaker fixed gap to sufficiently small perturbations of the tetrahedron, contacts and witness threshold.
