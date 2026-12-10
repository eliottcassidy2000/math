# Fractional thresholds and continuous saddle switches in the Erdős #50 prime tail

December 10, 2026. Extends the [integer saddle staircase](https://github.com/eliottcassidy2000/math/commit/ac33fff0a6f05677025a8dafc9c24d52928d1b3f) to positive fractional offsets uniformly, including an additional first saddle with no extra jump. The integer case is included only to calibrate the change. It does not decide the unconditioned derivative in [Erdős #50](https://conjectures.io/problems/erdos50-erdos-50).

Let \(X_P=P\sum_{p>P}B_p\log(p/(p-1))\), where the \(B_p\) are independent with probability \(1/p\). Put \(L=\log P,\ \ell=\log L\). For fixed \(0<c_0<c_1<\infty\), uniformly over integers \(c_0\ell\le j\le c_1\ell\), consider levels \(j-\tau\) with either \(\tau=0\) or \(\tau\) in any fixed compact subinterval of \((0,1)\). There is a fixed integer \(R=R(c_1)\) such that
\[
 \Pr(X_P>j-\tau)=(1+o(1))\sum_{\substack{0\le r\le R\\r+\tau>0}} T_r(j,\tau),
 \qquad
 T_r(j,\tau)=
 \frac{e^{r+\tau}(r+\tau)^{j+r}}{L^{j+r}((j+r)!)^2}.
\]
Thus each fixed adjacent saddle transition occurs, and all transitions are between *two* neighboring numbers of jumps. At integer thresholds, the \(r\)-to-\(r+1\) transition, \(r\ge1\), starts at \(j/\ell\sim1/\log(1+1/r)\). At noninteger levels there can also be an \(r=0\) saddle.

## Separate the small jumps and count visible marks

Fix a small constant \(\varepsilon>0\), set \(\eta=L^{-\varepsilon}\), and call jumps of size at least \(\eta\) visible. Set \(h=L^{-\varepsilon/2}\). Primes whose jump size \(u=P\log(p/(p-1))\) exceeds 1 have total probability \(O(P^{-1})\), negligible in the claimed range. Let \(Z\) be the sum of the remaining jumps smaller than \(\eta\). The bound \(\sum_{u<\eta}u/p\ll\eta/L\) follows from the prime sum of \(P/p^2\) for \(p\gg P/\eta\). Therefore
\[
 \log\mathbb E e^{Z/\eta}\le \sum_{u<\eta}(e^{u/\eta}-1)/p\ll 1/L,\qquad
 \Pr(Z>h)\le \exp(-h/\eta+O(1/L)).
\]
So one may sandwich the visible-jump threshold between \(j-\tau-h\) and \(j-\tau\), with an additive error smaller than any \(\exp(-C\ell^2)\).

Here \(\sum_{\eta\le u\le1}1/p\ll\ell/L\). Exactly \(k\) visible selected primes have the usual unordered weight \(1/k!\), individual weights \(1/(p-1)\), and common factor \(\prod_{\eta\le u\le1}(1-1/p)=1+o(1)\). The distinction between \(1/(p-1)\) and \(1/p\) is negligible. Repeated primes in an unrestricted \(k\)-tuple have total weight at most \(\binom{k}{2}O(P^{-1})(1+O(\ell/L))^k\); they are negligible even relative to the main term. For \(k=O(\ell)\), partition \([\eta,1]\) into bins of width comparable to \(L^{-B}\), \(B>\varepsilon+2\). The [effective prime number theorem](https://arxiv.org/abs/1809.03134), applied by partial summation and using \(u=P/p+O(P^{-1})\), gives each bin weight \((1+o(1/\ell))L^{-1}\int du/u\), uniformly. Indeed the transformed prime endpoints are between \(P+O(1)\) and \(O(PL^\varepsilon)\), their relative width is at least a fixed inverse power of \(L\), and \(\log p=L+O(\ell)\) there. Moving the threshold by at most \(O(kL^{-B})\) sandwiches the grid choice. Consequently the visible \(k\)-jump contribution is bounded above and below by the integrals
\[
 \frac{1+o(1)}{L^k k!}
 \int_{\substack{\eta\le u_i\le1\\ \sum_i(1-u_i)< k-j+\tau+\Delta}}
 \prod_i\frac{du_i}{u_i},
 \qquad |\Delta|\le h+O(kL^{-B}),
\]
up to the negligible additive errors above.

For \(k<j\) there are no eligible configurations after the small-jump truncation. If \(k=j,\tau=0\), every visible jump in a contributing tuple is within \(O(h)\) of 1, of total intensity \(O(h/L)\). Its contribution \(O((Ch/L)^j/j!)\) is negligible compared to \(T_1\) when \(j\ge c_0\ell\). This leaves positive total deficit \(d=k-j+\tau+\Delta=r+\tau+o(1)\).

## Deficit volume, and why large r cannot compete

For fixed \(r\) with \(r+\tau>0\) we have, uniformly in the stated ranges,
\[
 \int_{\substack{\eta\le u_i\le1\\\sum_i(1-u_i)<d}}\prod_i du_i/u_i
 =(1+o(1))\,e^{r+\tau}\frac{(r+\tau)^k}{k!}.
\]
On the deficit simplex \(v_i=1-u_i\ge0,\ \sum v_i<d\), the uniform law gives \(\sum v_i\to d\), \(\max v_i\to0\), and \(\mathbb E\sum v_i^2=O_d(k^{-1})\). On the part \(\max v_i\le1/2\), the density \(\prod(1-v_i)^{-1}\) is bounded by \(e^{2d}\) and converges in probability to \(e^d\). The removed part remains negligible despite its singular factors: if \(b\ge1\) coordinates satisfy \(v_i>1/2\), then \(b\le 2d\), and its integral is at most
\[
 e^{2d}\binom{k}{b}\bigl(\log(1/\eta)\bigr)^b
       \frac{(d-b/2)_+^{k-b}}{(k-b)!}.
\]
It loses an exponential factor against \(d^k/k!\) for fixed \(d\), even after the polynomial factors. Finally \(k|\Delta|\to0\), so replacing \(d\) by \(r+\tau\) preserves the asymptotic.

The same bound summed over \(b\le2d\) gives an upper bound \(d^k/k!\cdot\exp(O(r\log\ell))\) when \(2\le r\le D\log\ell\) and \(k=j+r\). Its log ratio to \(T_1\), after the unordered selection weight, is at most
\[
 -(r-1)\ell+j\log(r+1)+O(r\log\ell).
\]
For a sufficiently large fixed \(R(c_1)\), all \(r>R\) in this range are negligible even after summing. For \(r>D\log\ell\), the factorial-moment bound \(\Pr(\#\text{visible}\ge k)\le (C\ell/L)^k/k!\), applied at \(k=j+\lceil D\log\ell\rceil\), is \(o(T_1)\) for sufficiently large \(D=D(c_1)\). These comparisons prove the uniform finite-saddle formula.

## Exact lattice crossover

At \(c=j/\ell\), the leading discrete score of \(r\) is \(c\log(r+\tau)-r\), strictly concave in eligible \(r\). In a sufficiently small fixed proportional neighborhood of the equality of two neighbors \(r,r+1\), every other term is exponentially smaller in \(\ell\). Put \(a=\log((r+1+\tau)/(r+\tau))>0\). Their exact ratio in the formula is
\[
 \frac{T_{r+1}}{T_r}=
 \frac{e(r+1+\tau)\exp(a(j+r))}{L(j+r+1)^2}.
\]
In particular, for integers \(j\) within bounded distance of
\[
 J_*=\frac{\ell+2\log\ell-2\log a-1-\log(r+1+\tau)}{a}-r,
\]
the ratio is \((1+o(1))e^{a(j-J_*)}\). The integer phase matters: rounded thresholds need not have one limiting ratio. On subsequences with \(j-J_*\to b\), conditional on crossing the threshold, the weights of the two mechanisms converge to \(1/(1+e^{ab})\) and \(e^{ab}/(1+e^{ab})\), for the visible-jump cutoff used here.

## Moving the level instead of the integer count

Fix \(r\ge0\) and a sequence \(j/\ell\to c\) for which \(d_*=1/(e^{1/c}-1)\) lies strictly between \(r\) and \(r+1\). For this \(j\), put
\[
 d_0=\frac1{\exp(\ell/(j+r))-1},\qquad
 \tau_* = d_0-r-\frac{d_0(d_0+1)}{j+r}
          \bigl(2\log(j+r+1)-1-\log(d_0+1)\bigr)
          +O\!\left(\frac{(\log j)^2}{j^2}\right).
\]
Here \(\tau_*\) is the unique nearby root of \(T_{r+1}/T_r=1\): the displayed expansion follows by differentiating \(\log((d+1)/d)\) at \(d_0\). The root is in an interior compact interval, and hence for \(\tau=\tau_*+b/j\) with bounded \(b\),
\[
 \frac{T_{r+1}}{T_r}=(1+o(1))\exp\!\left(-\frac{b}{d_*(d_*+1)}\right).
\]
The limiting probability of the larger jump count is the corresponding logistic weight \(1/(1+\exp(b/[d_*(d_*+1)]))\). Unlike varying the integer \(j\), this allows a continuous interpolation. In particular the **first** fractional switch exists for \(0<c<1/\log 2\), at leading offset \(\tau=1/(e^{1/c}-1)\): the transition is between \(j\) and \(j+1\) jumps at a nonvanishing deficit, not the small boundary layer that appears when \(j=o(\ell)\).

The archive motivated three separate checks: [endpoint and saddle exponentials](https://github.com/eliottcassidy2000/math/commit/1a4dc28092c22ede2f0380d6650b193a800eb07e) suggested comparing all exponential rates rather than extrapolating from the first pair; [Pollock phase-lattice strips](https://github.com/eliottcassidy2000/math/commit/5d3f76d2a674c5e330f2c86317786e427a0c6875) suggested retaining the lattice correction instead of rounding the crossover away; [tournaplex factorial accounting](https://github.com/eliottcassidy2000/math/commit/9bf3844ee6284c85688c9ee119dbdd09e8c3b79c) suggested keeping the unordered selection factorial distinct from the ordered simplex-volume factorial.
