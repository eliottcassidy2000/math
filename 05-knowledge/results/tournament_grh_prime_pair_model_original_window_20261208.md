# The prime-pair model cancels the tournament diagonal, but cannot be the whole answer

This is an unconditional evaluation of a deterministic Hardy–Littlewood **model**, not an asymptotic for actual prime pairs. It sharpens the [real primitive-pair target](primitive_cube_tournament_grh_20261208.md) on its own original compact tournament window, including the principal conductor \(q=1\). The exponential control below explains which constants belong to the observer rather than the arithmetic. For the singular-series method see [Montgomery–Soundararajan](https://arxiv.org/abs/math/0409258).

## The conductor charge is universal

Let \(\chi\) be primitive of conductor q, allowing the trivial character of conductor 1. Write \(r_p(h)=p-1\) if \(p\mid h\), \(p-2\) otherwise, and \(N_q(h)=\prod_{p^k\parallel q}p^{k-1}r_p(h)\). The gap model is
\[
 B_q(h)=\mathfrak S(h)\frac{c_q(h)}{N_q(h)},
\]
where \(\mathfrak S(h)=\prod_p p r_p(h)/(p-1)^2\) is the prime-pair singular series, \(c_q\) the Ramanujan sum, and \(B_q(h)=0\) when there are no eligible residues. For q=1 this is the ordinary singular series. Explanation: distribute the model mass uniformly over eligible starting residues and weight a start a by \(\chi(a)\overline{\chi(a+h)}\). Summing that factor over \(a\bmod q\) gives \(c_q(h)\), by the squared magnitude of the primitive Gauss transform on unit frequencies. Thus the model depends on conductor, not the individual primitive character. This distribution is a model choice; no estimate of its agreement with actual pairs is used here.

Write \(z=p^{-s}\). The Dirichlet series of \(B_q\) is \(\zeta(s)\zeta(s+1)H_q(s)\) with local factors
\[
 H_{q,p}(s)=
 \begin{cases}
  1-(z-1)^2/(p-1)^2,&p\nmid q,\\
  (1-z/p)\,p z^{k-1}(p z-1)/(p-1)^2,&p^k\parallel q .
 \end{cases}
\]
Indeed off q the local weight is \(p r_p(h)/(p-1)^2\); at \(p^k\parallel q\) replace it by \(p^{2-k}c_{p^k}(h)/(p-1)^2\). Summing the geometric series in the valuation and multiplying by \((1-z)(1-z/p)\) gives the factors. For a primitive even conductor, k≥2 at p=2 and the odd-gap Ramanujan factor is zero. The product converges normally for \(\Re s>-1/2\). Every factor equals 1 at zero; the ordinary factors have zero derivative and the conductor factors have derivative \(-k\log p\). Hence \(H_q'(0)=-\log q\). At s=1 a conductor factor cancels the \(\zeta(s)\) pole for q>1; when q=1 the residue is 1 since \(H_1(1)=\prod_p(1-p^{-2})\).

## Transfer to the actual compact tournament window

Use the original signed ramp response
\[
 S_\chi(X)=\sum_{n\ge1}\Lambda(n)\chi(n)W(n/X),\qquad
 W(u)=(1-u/2)_+-2(1-u)_+,\quad u\ge0.
\]
Set \(K(v)=\int_0^\infty W(u)W(u+v)\,du\), \(A=K(0)\), \(J=\int_0^2 W(u)^2\log u\,du\), and \(c_K=\lim_{s\to0}(\widetilde K(s)-A/s)\), where \(\widetilde K\) is the Mellin transform. The exact squared length of \(S_\chi\) has a diagonal and twice the real positive-gap sum. For each positive gap h the model for the latter is \(XB_q(h)K(h/X)\). Since \(\int_0^2 W=0\), \(\widetilde K(1)=\frac12(\int W)^2=0\). Thus for q=1 the model's ordinary s=1 pole is removed by the *same signed window* that removed the prime main term in the tournament stream.

For this particular W,
\[
 24K(v)=
 \begin{cases}
  8-12v-12v^2+13v^3&0\le v\le1,\\
  -12v+12v^2-3v^3&1\le v\le2,\\
  0&v>2.
 \end{cases}
\]
This follows by splitting at the breakpoints of W and its translate. Integrating gives \(A=1/3,\ c_K=-11/18,\ J=(2/3)\log2-17/18\). For parameters \(-1<\Re s\) away from zero the piecewise polynomial gives the meromorphic continuation of the Mellin integral, and \(\widetilde K(s)=O((1+|\Im s|)^{-2})\) on the contour \(\Re s=-1/4\) (twice integrate by parts, continuing the constant at the left endpoint). The elementary zeta growth bounds on that contour make the shifted Mellin integral absolutely convergent. The residue of \(\widetilde K(s)\zeta(s)\zeta(s+1)H_q(s)X^s\) gives
\[
 \sum_{h\ge1}B_q(h)K(h/X)
   =-\frac A2\log X
     +\frac A2\big(\log(q/(2\pi))-\gamma\big)-\frac{c_K}2
     +O_q(X^{-1/4}).
\]
Here \(\gamma\) is Euler's constant. The diagonal is \(X(A\log X+J)+o_q(X)\) by the prime number theorem with its classical error; prime powers and the omitted local primes contribute \(o_q(X)\). If \(R_\chi(X)\) is **actual positive-gap sum minus model positive-gap sum**, it follows that
\[
 \boxed{|S_\chi(X)|^2
   =\frac X3\left(\log(2q/\pi)-\gamma-1\right)+2\Re R_\chi(X)+o_q(X).}
\]
The same asymptotic with the same residual holds for the rounded character readout, since the rounding error is bounded at fixed q and \(S_\chi(X)=o_q(X)\) by the PNT in progressions. The local model cancels *all* of the leading \(X\log X\) term. But positivity forces
\[
 \liminf_{X\to\infty}\frac{\Re R_\chi(X)}{X}
 \ \ge\ \frac{\gamma+1-\log(2q/\pi)}6.
\]
This is positive for \(q<(\pi/2)e^{\gamma+1}=7.6049\ldots\). In particular it is **0.338133… at conductor 1**, **0.155031… at 3**, and **0.0138147… at 7**. These are floor tests for any proposal to cancel the residual more strongly; \(\Re R=o(X)\) on the original window is impossible already for RH. The desired \(\Re R=O_q(X)\) is exactly the square-root character bound for this smoothed response, and across primitive conductors is equivalent to the previous GRH criterion.

## A change of window separates model geometry from conductor geometry

For the uncentered exponential \(W(u)=e^{-u}\), use primitive nonprincipal characters. Then \(K(v)=e^{-v}/2,\ A=1/2,\ c_K=-\gamma/2,\ J=(-\gamma-\log2)/2\), and the same formula gives model energy
\[
 \frac X2(\log q-\gamma-\log(4\pi)).
\]
Here the model energy stays negative up to \(4\pi e^\gamma=22.38\ldots\), and the required residual floor at q=3 is \(0.5024069\ldots\,X\). For a principal character one must retain the uncanceled main term or work with the compact centered window above.

Thus the \(-k\log p\) charge per prime-power slot is invariant between the observers. The threshold (between 7 and 8 for the compact window, between 19 and 23 for the exponential one) is **not** invariant. It comes from the autocorrelation finite part and the logarithmic self-energy, not an exceptional-prime classification. A successful proof has to control the real aggregate residual, including its compulsory order-X part, rather than assigning individually tiny errors to every modeled gap.
