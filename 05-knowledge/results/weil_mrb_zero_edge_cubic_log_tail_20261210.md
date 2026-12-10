# The MRB zero edge has a sharp cubic-log tail

December 10, 2026. The [zero-edge argument](https://github.com/eliottcassidy2000/math/commit/b95a50f40cd6a5347be129df6898c5d2cff8c48b) bounded the last-strip intensity by every power of the strip width. Here is its first logarithmic asymptotic. Let \(m\) be the number of nonzero Fourier classes of the periodic twist, and let \(v_*\) be the normalized edge from that argument. For the expected number \(I(\delta)\) of zeros per unit imaginary length in \(v_*-\delta<\operatorname{Re}w\le v_*\) in the limiting random field,
$$
\lim_{\delta\downarrow0}
 \frac{-\log I(\delta)}{(\log(1/\delta))^3}
 =\frac{m}{12\pi v_*^2}.
$$
The same constant holds conditionally at the edge \(\sqrt x\,v_*\) for each fixed \(X=x>0\). The statement concerns the limiting random field, not uniform deterministic zeros of the original deformation.

## A phase-alignment estimate

Use the normalized tail radii \(r_j(v)\) of the cited edge argument, and \(H(v)=\mathbb E\log^+|\sum_{j\ge1}r_j(v)U_j|\). Enumerating the \(m\) active classes gives \(c_j=(2\pi/m)j+O(1)\); the nonzero Fourier coefficients take only finitely many absolute values. Consequently, writing \(a=v_*\sqrt{2\pi/m}\), for every \(\eta\in(0,a)\) there is a constant \(C=C_\eta\) so that, uniformly for \(v\) sufficiently near \(v_*\),
$$
 C^{-1}e^{-(a+\eta)\sqrt j}
 \ \le\ r_j(v)\ \le\
 C e^{-(a-\eta)\sqrt j}.
$$
Indeed the polynomial coefficient factor changes its logarithm by only \(O(\log(j+1))\). The total tail radius \(B(v)=\sum_jr_j(v)\) has \(B(v_*)=1\) and \(B'(v_*)<0\), so with \(v=v_*-\delta\) there are constants \(0<b<B_1\) such that \(b\delta\le B(v)-1\le B_1\delta\). Set \(L=\log(1/\delta)\).

**Upper bound.** Write \(Z=\sum r_jU_j\). On \(|Z|>1\), every phase must pay at most \(B_1\delta\) against the direction of \(Z\), since the nonnegative deficits \(r_j(1-\cos(\arg U_j-\arg Z))\) sum to \(B(v)-|Z|\). Thus for \(j\ge2\), the distance from the first phase is \(O(\sqrt{\delta/r_j}+\sqrt{\delta/r_1})\). Conditioning on the first phase bounds the probability of \(|Z|>1\) by the product, over any initial finite set of indices \(j\ge2\), of \(\min(1,C'\exp((-L+(a+\eta)\sqrt j)/2))\). Independence is used for these necessary individual relative-phase constraints, not for the original deficits. Take \(n=\lfloor (L/(a+\eta))^2\rfloor\); the product is bounded above by
$$
\exp\left[-\tfrac12\sum_{j=2}^{n}(L-(a+\eta)\sqrt j)+O_\eta(n)\right]
=\exp\left[-\frac{L^3}{6(a+\eta)^2}+O_\eta(L^2)\right].
$$
On that event \(\log^+|Z|\le B_1\delta\), so the same leading bound holds for \(H(v)\).

**Lower bound.** Now take \(n=\lceil((L+3\log L)/(a-\eta))^2\rceil\). By integrating the exponential upper bound, the omitted radius is \(O_\eta((1+\sqrt n)e^{-(a-\eta)\sqrt n})=o(\delta)\). Force the first \(n\) phases to lie within
$$
t_j=\min\{1,\sqrt{b\delta/(4n r_j(v))}\}
$$
of the positive real direction. Their total real-part deficit is at most \(b\delta/8\) by \(1-\cos t\le t^2/2\). Even if the tail points in the opposite direction, the additional deficit is at most twice its radius. Thus \(\operatorname{Re}Z\ge1+b\delta/2\) for small \(\delta\). The event probability is exactly \(\prod_{j\le n}(t_j/\pi)\). Using the upper bound on the radii, minus its logarithm is at most
$$
 n\log\pi+\tfrac12\sum_{j=1}^n
 \bigl(L-(a-\eta)\sqrt j+O_\eta(\log L)\bigr)_+
 =\frac{L^3}{6(a-\eta)^2}+O_\eta(L^2\log L).
$$
For this evaluation use \(\sum_{j\le(L/k)^2}(L-k\sqrt j)=L^3/(3k^2)+O(L^2)\); the positive-part function is 1-Lipschitz and changing the cutoff by \(O(L\log L)\) costs at most the same error. The extra factor \(\log(1+b\delta/2)\) in the lower bound for \(H(v)\) costs only \(O(L)\) on the logarithmic scale. Letting \(\eta\downarrow0\) in both estimates proves \(-\log H(v_*-\delta)\sim L^3/(6a^2)\).

## From Jensen mass to zero mass

For a convex Jensen correction \(h\) with \(h(s)=0\) for \(s\ge r\), write \(\mu=h''\). Distributional integration gives \(h(r-\delta)\le\delta\,\mu((r-\delta,r])\); the right slope bound gives \(\mu((r-\delta,r])\le h(r-2\delta)/\delta\). Thus \(h\) and its last-strip curvature mass have the same leading cubic-log constant. The factor \(1/(2\pi)\) converting to zeros and rescaling the horizontal distance by \(\sqrt x\) do not affect that constant.

For the uniform mixture in \(X\), the Jensen correction is \(\overline H(s)=\int_0^1 H(s/\sqrt x)\,dx\). It is bounded above by \(H(v_*-\delta)\) when \(s=v_*-\delta\), since \(H\) is convex and nonincreasing. Restricting \(x\) to the interval \([(s/(v_*-\delta/2))^2,1]\) of length comparable to \(\delta\) gives the lower bound \(\gg\delta H(v_*-\delta/2)\). Hence mixing preserves the same cubic-log constant before the final curvature estimate. For the alternating twist \(m=1\): the constant is \(1/(12\pi v_*^2)\).

## Second term: the logarithmic saddle amplitudes survive

There is also a next-order expansion, with \(L=\log(1/\delta)\) and \(a=v_*\sqrt{2\pi/m}\):
$$
-\log I(\delta)=\frac{L^3}{6a^2}+
 \frac{L^2\log L}{4a^2}+O(L^2).
$$
For the required uniform coefficient estimates, on indices \(j\le C_1L^2\) use
\(\log r_j(v_*-\delta)=-a\sqrt j-\tfrac34\log j+O(1)\). This follows from \(c_j=(2\pi/m)j+O(1)\), bounded nonzero Fourier coefficients, and \(\delta\sqrt j=o(1)\). For any \(Q=L+2\log L+O(1)\),
$$
\sum_{j\ge1}\bigl(Q-a\sqrt j-\tfrac34\log j\bigr)_+
=\frac{L^3}{3a^2}+\frac{L^2\log L}{2a^2}+O(L^2).
$$
Indeed only \(j=O(L^2)\) contribute. By the Lipschitz bound for positive parts, replacing \(\log j\) by \(2\log L\) costs \(O(\sum_{j\le C_1L^2}|\log(j/L^2)|)=O(L^2)\), by integral comparison near zero as well as away from zero. Sum the remaining square-root ramp at effective height \(L+\tfrac12\log L+O(1)\).

For the probability upper bound, cover the direction circle by an \(O(\delta)\)-mesh. Replacing \(\arg Z\) by its nearest mesh point adds at most \(O(\delta)B(v)\) to the cosine deficit, by the Lipschitz bound for cosine. Thus \(|Z|>1\) implies that for one of \(O(\delta^{-1})\) fixed directions the centered deficit sum is \(O(\delta)\). For a fixed direction its independent summands are \(r_j(1-\cos\Theta_j)\) with uniform \(\Theta_j\). By the quadratic lower bound for \(1-\cos\theta\) on \([-\pi,\pi]\),
$$
\mathbb E e^{-u(1-\cos\Theta_j)}\le
\min(1,C_2 u^{-1/2})\quad (u>0).
$$
Apply exponential Markov with \(t=L^2/\delta\), keeping only indices with \(t r_j\ge1\). The Markov cost is \(O(t\delta)=O(L^2)\) in the log and the direction mesh costs \(O(L)\). The product contributes minus one half of \(\sum_j(\log(t r_j))_+\), up to \(O(L^2)\). To justify that all contributing indices have \(j=O(L^2)\), use the fixed two-sided exponential comparison above. The displayed ramp evaluation with \(Q=\log t\) then gives the claimed second term as an upper bound on the event probability.

For the lower bound use the prior arc allocation with \(n=\lceil((L+3\log L)/a)^2\rceil\). Its omitted radius is \(o(\delta)\) even with \(v=v_*-\delta\): the radii are at most \(C_3 j^{-3/4}\exp[-(a-O(\delta))\sqrt j]\), and integrating after \(y=\sqrt j\) gives a tail at most \(O((\sqrt n)^{-1/2}\exp[-(a-O(\delta))\sqrt n])\). The negative log of the arc event is
$$
n\log\pi+\tfrac12\sum_{j\le n}\bigl(\log(4n/(b\delta))+\log r_j\bigr)_+.
$$
Here \(\log(4n/(b\delta))=L+2\log L+O(1)\), and the estimate by the full ramp sum is an upper bound on this cost. The extra factor \(\log(1+b\delta/2)\) contributes only \(O(L)\). This proves the two-term expansion for the Jensen correction. Changing \(\delta\) by a fixed factor changes its displayed main terms by \(O(L^2)\), so the same curvature and mixing sandwiches transfer both terms to \(I(\delta)\).
