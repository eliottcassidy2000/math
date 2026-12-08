# Finite-time mixing for the totient prime-log head

This extends the [prime-log and totient-cumulant atlas](https://github.com/eliottcassidy2000/math/commit/2cf7f5baae0332fbad1531d8a067aa7f306a64d8). Exact Fourier diagonalization there takes the averaging time to infinity **before** the prime cutoff moves. The estimate here allows both to grow. It is unconditional and is not an Erdős #50 pointwise estimate.

Let \(a_p=\log(p/(p-1))\), \(Y_y=\sum_{p\le y} B_p a_p\) with independent \(B_p\) of mean \(1/p\), and \(\Phi_y(t)=\mathbf E e^{itY_y}\). For each fixed integer \(k\ge1\), write
\[
 D_{k,y}=\prod_{p\le y}
 \sum_{j=0}^k\binom{k}{j}^2 p^{-2j}(1-1/p)^{2(k-j)}
 \asymp_k (\log y)^{-2k}.
\]
For \(u=\log T/(2\log y)\) exceeding a constant depending only on \(k\), prove
\[
 \left| T^{-1}\int_0^T|\Phi_y(t)|^{2k}\,dt-D_{k,y}\right|
 \le 2T^{-1/2}+(C_k/u)^u.
\]
In particular the average is asymptotic to \(D_{k,y}\) as \(y\to\infty\) if
\[
 \log T\ \ge (4k+\eta)\log y\,
        \frac{\log\log y}{\log\log\log y}
\]
for any fixed \(\eta>0\) and all sufficiently large \(y\). This is far less time than first bounding all possible addresses by an exponential in \(y\). The stated two-sector estimate uses a convenient cut, but changing that cut improves the subsequent time criterion from \(4k+\eta\) to \(2k+\eta\): take \(D\le Q=T/(\log y)^{2k+1}\) instead of \(D\le\sqrt T\). In general the same proof bounds the error by \(2Q/T+(C_k/u_Q)^{u_Q}\), where \(u_Q=\log Q/\log y\). The new first term is \(o((\log y)^{-2k})\) and \(u_Q\log u_Q>(2k+\eta/2)\log\log y\) eventually at the improved time. No sharpness of the new constant is claimed.

**Proof.** In the moment expansion let \(S_p,T_p\) be two independent \(\operatorname{Bin}(k,1/p)\) counts, and set \(c_p=S_p-T_p\). It is the expected average of \(e^{it A}\) for
\[
 A=\sum_{p\le y}c_p a_p,\qquad D=\prod_{p\le y} p^{|c_p|}.
\]
At the largest prime with \(c_p\ne0\), the rational product \(e^A\) has nonzero valuation, since no smaller mark has that prime in its numerator or denominator. Thus \(A=0\) exactly for identical binomial counts, with probability \(D_{k,y}\). Otherwise \(e^A=b/c\) for distinct positive integers \(b,c\le D\); integrating \(1/t\) between these integers gives \(|A|\ge1/D\). On \(D\le\sqrt T\) the absolute oscillatory average is at most \(2/\sqrt T\).

To price the other addresses, for \(\theta\ge0\) use \(|S_p-T_p|\le S_p+T_p\) and the binomial generating function:
\[
 \mathbf E D^{\theta/\log y}
 \le\exp\!\left(2k\sum_{p\le y}
   (p^{\theta/\log y}-1)/p\right)
 \le \exp(C'_k(e^\theta-1)).
\]
The last bound uses \(e^{\theta v}-1\le v(e^\theta-1)\) for \(0\le v\le1\) and the elementary prime estimate \(\sum_{p\le y}(\log p)/p\ll\log y\) by partial summation from Chebyshev. Markov with \(e^\theta=u/C'_k\) gives \(\Pr(D>\sqrt T)\le(eC'_k/u)^u\). Combine the two sectors. In the displayed time range the tail is \(o((\log y)^{-2k})\), since \(u\log u\ge(2k+\eta/2-o(1))\log\log y\).

The same estimate holds for any translated time interval of length \(T\), because the extra factor for frequency \(A\) has modulus one. There is also an unconditional variant with a general head of independent Bernoulli prime bits of activation probability \(\le C/p\), with the identical bound (and the actual diagonal product for those probabilities). Thus the finite-time estimate uses the arithmetic divisibility for separation, while its validity on moving heads uses a genuinely probabilistic height budget; algebraic independence of the logarithms would not by itself give that budget.

**Boundary.** The earlier [sharp gap law and pointwise spike certificate](../erdos50_40_overnight_20261208/PRIME-GAP-SPIKES.md) concern the real distribution at a specified centre. This is an averaged time statement about finite Fourier moments, not a pointwise upper or lower density. It does not yet reach arbitrary fixed polynomial \(T=y^A\), and does not control the rare tall-address contributions conditioned on landing in a microscopic window. It supplies an explicit regime in which the exact-resonance argument is legitimately uniform.
