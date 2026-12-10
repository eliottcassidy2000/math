# Sharp stretched correction to the MRB Euler transform

Let \(f(z)=\exp(\operatorname{Log}z/z)-1\) on the right half-plane, with the principal logarithm. For fixed \(b>0\), put
\[
 a_k(b)=\sum_{j=0}^k(-1)^j\binom kj f(b+j),\qquad
 \Phi(k)=\sqrt{\frac{\log k}{\log\log k}}\quad(k>e).
\]
These are the signed forward differences used by the [Euler transform](https://dlmf.nist.gov/3.9.ii). The sharp envelope is
\[
 \boxed{\ \limsup_{k\to\infty}
       \frac{\log\!\big(k^b |a_k(b)|\big)}{\Phi(k)}
          =\frac{\pi}{\sqrt2}.\ } \tag{1}
\]
Use \(\log 0=-\infty\). Neither a full asymptotic equivalent nor an eventual sign is asserted. For the [MRB constant A037077](https://oeis.org/A037077), let \(R_K\) be the error after keeping the terms \(k=0,\ldots,K\) in \(-\sum_{k\ge0}2^{-k-1}a_k(1)\). Then
\[
 \boxed{\ \limsup_{K\to\infty}
       \frac{\log\!\big(2^K K |R_K|\big)}{\Phi(K)}
          =\frac{\pi}{\sqrt2}.\ } \tag{2}
\]
In particular the geometric factor \(2^{-K}\) is correct but a plain \(O(2^{-K}/K)\) bound is false. The same law holds with \(K^b\) for the shifted alternating sum starting at \(b\), so starting at the first nonzero MRB term does not remove the stretched correction; it changes the polynomial factor.

## 1. The hidden maximum is off the real axis

Write \(s=x(1+it)\) with \(x>0\), and \(L=\log(1/x)\). Then exactly
\[
 xL\,\Re\frac{\operatorname{Log}s}{s}
   =\frac{L\left(-L+\tfrac12\log(1+t^2)+t\arctan t\right)}{1+t^2}.
\]
Along \(|t|/L\to c\in(0,\infty)\) this tends to
\[
 g(c)=-c^{-2}+\frac{\pi}{2c}.
\]
If \(|t|/L\to0\), the numerator inside parentheses is negative eventually. If \(|t|/L\to\infty\), dropping its negative term gives a limsup of zero: \(L/|t|\to0\) and \(L\log(1+t^2)/(1+t^2)\to0\). Applying these observations to an arbitrary nearly maximizing sequence proves a sharp maximum, attained asymptotically at \(t=\pm4L/\pi\). In particular, with \(C=\pi^2/16\),
\[
  \lim_{x\downarrow0}x\log(1/x)\log\sup_{y\in\mathbb R}|f(x+iy)|=C. \tag{3}
\]
Indeed \(|f|\le1+\exp(\Re(\operatorname{Log}s/s))\), while on the exhibited ray \(|f|\ge\exp(\Re(\operatorname{Log}s/s))-1\). The latter point stays near zero, \(|s|=O(xL)\); in contrast, \(f(x)\to-1\) along the real axis. This directional distinction is crucial for the lower bound.

## 2. Rice integral and the upper envelope

For \(0<x<b\), the beta kernel gives
\[
 a_k(b)=\frac{1}{2\pi i}\int_{\Re s=x}
          f(s)B(b-s,k+1)\,ds . \tag{4}
\]
To verify it, write \(B(b-s,k+1)=k!/\prod_{j=0}^k(b+j-s)\) and close the upward vertical line to the right, clockwise. The residue at \(s=b+j\) is \((-1)^{j+1}\binom kj f(b+j)\). The closing arc vanishes because \(f(s)=O(\log|s|/|s|)\) uniformly far out in the right half-plane. For \(0<x<\min(b/2,1/2)\) and \(k\ge1\), keeping two denominator factors shows
\[
 |B(b-x-iy,k+1)|\le C_b B(b-x,k+1)(1+y^2)^{-1}
                 \le C'_b k^{x-b}(1+y^2)^{-1}.
\]
The last step follows by bounding the beta integrand \((1-u)^k\le e^{-ku}\), and \(b-x\) ranges over a compact positive interval. Thus
\[
 \log(k^b |a_k(b)|) \le O_b(1)+x\log k
                        +\log\sup_y|f(x+iy)|.
\]
Use \(x=\sqrt{2C/(\log k\,\log\log k)}\). Then \(\log(1/x)\sim(\log\log k)/2\), and the two variable terms on the right have equal leading size \(\sqrt{2C}\,\Phi(k)\). This proves the upper bound \(2\sqrt{2C}=\pi/\sqrt2\) in (1).

## 3. Inverting the upper bound gives a matching obstruction

The Newton representation, valid throughout \(\Re z>0\), is
\[
 f(z)=\sum_{k=0}^{\infty}(-1)^k\binom{z-b}{k}a_k(b). \tag{5}
\]
For a direct proof choose \(0<x<\min(b/2,1/2,\Re z)\) in (4), then sum the kernels. For fixed \(z\) the coefficient magnitude is \(O_{z,b}(k^{b-1-\Re z})\) by the product formula (a terminating product is harmless). The bounds above give absolute convergence and allow interchanging the sum and line integral. For each \(s\) on the line, the beta integral and the binomial series give
\[
 \sum_{k\ge0}(-1)^k\binom{z-b}{k} B(b-s,k+1)
 =\int_0^1 u^{b-s-1}\,u^{z-b}\,du=\frac1{z-s};
\]
the same coefficient bound justifies the other interchange. Cauchy's formula, closing again on the right, gives (5). For \(z\) near zero the coefficient bound can be taken uniform there: \((-1)^k\binom{z-b}{k}=\prod_{j=1}^k (1+(b-z-1)/j)\), and the large-\(j\) logarithmic absolute values sum to \((b-1-\Re z)\log k+O_b(1)\); finitely many initial factors have a uniform upper bound.

Suppose now that the limsup in (1) were smaller than \(\pi/\sqrt2\), and take \(d\) positive strictly between it and \(\pi/\sqrt2\). By (5), at all small \(z\) with \(x=\Re z>0\),
\[
 |f(z)| \le O_b(1)+O_b\left(\sum_{k\ge k_0} k^{-1-x}\exp(d\Phi(k))\right).
\]
The limsup of \(xL\) times the logarithm of the sum is at most \(d^2/8\). Here are the details. Group \(k\) by unit intervals of \(u=\log k\); within each such interval the aggregate contribution is bounded by a constant times \(\exp(-xu+d\sqrt{u/\log u})\) evaluated at its integer left endpoint (passing from \(u\) to \(u+1\) changes the square-root term by a bounded amount). For the real exponent, scale \(u=v/(x^2L)\). Multiplication by \(xL\) gives
\[
 -v+d\sqrt{\frac{vL}{\log(v/(x^2L))}}
    \longrightarrow -v+d\sqrt{v/2}.
\]
This is uniform on compact positive \(v\). When \(v\to\infty\), the penalty \(-v\) dominates because \(\log u\ge L\). When \(v\to0\) with \(u\ge x^{-1}\), the positive term is bounded by \(d\sqrt v\); for the rest, \(u<x^{-1}\) with \(u\ge 2\), the scaled positive term is \(O(\sqrt{x}L)\). The limiting supremum is therefore \(d^2/8\). To pass from the supremum to the discrete sum, reserve a factor \(\exp(-\eta xu)\), \(\eta\in(0,1)\), for summability and apply the supremum calculation with \(x\) replaced by \((1-\eta)x\). The factor \(O(1/x)\) is negligible on the logarithmic scale, and letting \(\eta\downarrow0\) gives the stated bound. Evaluating at the near-zero points reaching (3) contradicts \(d^2/8<C\). This proves (1) without assuming the absence of cancellations in the Rice integral.

## 4. From differences to transformed tails

For \(0\le t<1/2\), summing the finite-difference formula gives
\[
  \sum_{k\ge0} a_k(b)t^k
   =\frac{1}{1-t}\sum_{j\ge0}f(b+j)
        \left(\frac{-t}{1-t}\right)^j .
\]
The left converges absolutely at \(1/2\) by (1)'s upper bound, and the right converges there in the Abel limit to twice the shifted alternating sum (the original terms eventually decrease to zero). At \(b=1\) the MRB convention has the opposite overall sign. The estimate on \(a_k\) bounds the error tail with the same upper envelope: for any \(d>\pi/\sqrt2\), \(|a_k(b)|\le k^{-b}\exp(d\Phi(k))\) eventually, and \(\Phi'(k)=o(1)\), so the successive upper majorants after multiplication by \(2^{-k}\) decrease geometrically beyond any sufficiently large cutoff. If the limsup for the error were smaller, \(R_{K-1}-R_K\), which is the \(K\)-th transformed term up to the overall sign convention, would give the same smaller envelope for \(a_K(b)\) (adjacent \(\Phi\)'s have ratio tending to 1). This contradicts (1) and proves (2). The result concerns the fixed Euler transform, not competing convergence accelerators and not irrationality.

As an arithmetic normalization check, for \(f(s)=1/s\) formula (4) simply gives \(a_k(b)=B(b,k+1)\) by the elementary integral of \(1/(b+j)\). The residual factor after \(k^{-b}\) is then bounded: the stretched term proved here detects the specific off-axis growth of \(\exp(\operatorname{Log}s/s)\). Evaluating the exact scaled expression of Section 1 at \(t=4L/\pi\) gives approximately \(0.6405397,0.6235800,0.6189606\) at \(L=100,500,2000\), approaching \(C=0.6168503\); this checks the normalization, not the proof.

## Archive connections

The [negative-axis MRB saddle](https://github.com/eliottcassidy2000/math/commit/ac8af8545a39f7eed6b4b453d7c08d34f04d0377) motivated looking for a different directional saddle rather than extrapolating a real-axis rate. The archived [Cayley frequency warp](https://github.com/eliottcassidy2000/math/commit/6c5355885c7d23baaae8044fbdf31bf2da5585b9) suggested resolving the moving imaginary coordinate explicitly. The [finite-difference digit obstruction](https://github.com/eliottcassidy2000/math/commit/36d018f8c75d5712c18f115b282dd4c7746e9944) suggested using inverse reconstruction to prove the sharpness of a readout, rather than guessing signs at all indices. This is distinct from the negative-axis generating-function result and from the periodic-twist microtime laws.
