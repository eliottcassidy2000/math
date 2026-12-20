# Even-radix phase floors and ceilings are dual in the high strip

[Gauss's binary identity](https://github.com/eliottcassidy2000/math/blob/e7bb630a5ce904c9f01f9a538d11e122c6035852/research/gauss-erdos935-diamond-binary-phase-limsup-liminf-duality.md) relates the extrema of disagreement \(D_n=2\|b^n\theta\|\), with the finite-bank edge correction tending to zero. In even radix \(b\), the exact extension is
\[
 \liminf D_n+b\limsup D_n=b
 \quad\text{if }\liminf D_n\ge \frac{b-2}{b-1},
\]
except for the orbit that eventually fixes at folded coordinate \((b-2)/(2(b-1))\). In binary this exception is precisely the eventually-zero orbit. For higher even radix the high-strip hypothesis is essential.

## Gate proof

Set \(u_n=\|b^n\theta\|\), \(w=(b-1)/(2b)\), \(v=(b-2)/(2(b-1))\), and \(\ell=(b-2)/(2b)\). The two highest affine branches of \(F(u)=\|bu\|\) on \([0,1/2]\) are
\[
 F(u)=v+b(u-v) \quad(\ell\le u\le w),\qquad
 F(u)=b/2-bu \quad(w\le u\le1/2).
\]
For \(b\ge4\), \(\ell<v<w\). Under the liminf hypothesis, the tail remains above some fixed \(L\in(\ell,v)\). It cannot visit \([L,v)\): otherwise it would remain on the increasing affine branch and the negative displacement from \(v\) would grow by a factor \(b\) until it fell below \(L\). Thus all late values are at least \(v\). If one equals \(v\) the tail fixes there. Otherwise every run in \((v,w)\) is strictly increasing and eventually reaches the top branch. For \(b=2\) the same reasoning uses \(v=\ell=0\) and a nonzero tail.

Every excursion from one top-branch time to the next, with the starting top point excluded, has minimum at the first image of that starting point: the intermediate lower-branch points increase, including the final step to the next top point. The limsup is also seen along top-branch times, since the lower points are smaller. Hence \(\liminf u_n=b/2-b\limsup u_n\), giving the asserted formula.

The exceptional fixed point has \(D_n=(b-2)/(b-1)\); its two extrema do not satisfy that affine law. The first three [high persistent floors](https://github.com/eliottcassidy2000/math/blob/55b8999032b39c4147588a5c07cbead2b55c2af4/research/gauss-erdos935-diamond-third-persistent-phase-even-radix.md) all exceed this threshold: the smallest of them in folded coordinates is \(w b^2(b^2-1)/(b^4+1)>v\), since \((b-1)^2(b^2+1)<b^4+1\). Thus within this high regime, each ceiling classification transfers to its corresponding floor with no further return-word estimates. Outside the regime this is not an equivalence of the two global spectra; for example an even radix admits the zero fixed orbit regardless of the nonzero high-strip dynamics.

This is a result about the phase readout of the limiting model, not an estimate on actual prime blocks.
