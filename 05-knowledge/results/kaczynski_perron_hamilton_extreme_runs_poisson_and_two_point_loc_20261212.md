# Extreme Hamilton runs: Poisson locations and a two-point maximum

2026-12-12. The [joint traffic CLT](https://github.com/eliottcassidy2000/math/commit/0800f596ec726cb965ca1071332a8506ecc4df31)
describes the bulk. For the same tilted Perron path model, large
individual runs have a disjoint finite-dimensional description:
their normalized run-index locations are Poisson, and the maximum
concentrates on two consecutive integers.

Use the fixed strongly connected quotient, positive tilts \(z_i\),
stationary probabilities \(\pi_i\), total mean \(\bar\mu\), and
class-specific positive Poisson run laws \(L_i\) of the
[exact run decomposition](kaczynski_perron_run_hamilton_exact_constant_arbitrary_proportions_20261212.md).
Choose uniformly among the counted Hamilton paths with
\(k_i=Np_i+O(\sqrt N)\), \(p_i=\pi_i\mathbb E L_i/\bar\mu>0\).
Write \(q\) for the number of runs and use locations \(a/q\)
for the \(a\)-th run. For class thresholds \(u_i(N)\to\infty\)
of order \(O(\log N)\) put
\[
          \tau_i=\Pr(L_i\ge u_i),\qquad
          \theta_{i,N}=\frac{N\pi_i}{\bar\mu}\tau_i .
\]
Along any subsequence where \(\theta_{i,N}\to\theta_i<\infty\),
the class-marked exceedances converge to independent Poisson
point processes on \([0,1]\) of intensity \(\theta_i\,dx\).
The same holds conditional on a fixed start and end class,
even for a periodic quotient.

## 1. Exact marking identity

Partition \([0,1]\) into finitely many intervals \(I_b\) and
let \(q_{ib}\) count how many class-\(i\) visits of the quotient
word lie in block \(b\). Let \(C_{ib}\) count such visits whose
length is at least \(u_i\). Conditional on the quotient word,
expand a product of falling factorials \(\prod_{i,b}(C_{ib})_{a_{ib}}\).
Marking these ordered disjoint runs gives the factor
\(\prod_{i,b}(q_{ib})_{a_{ib}}\prod_i\tau_i^{a_i}\),
where \(a_i=\sum_b a_{ib}\). In the class-total mass replace
\(\Pr(S^{(i)}_{q_i}=k_i)\) by
\[
         \mathbb E\left[
            \Pr(S^{(i)}_{q_i-a_i}=k_i-Y_i)
                   \right],
\]
where \(Y_i\) is a sum of \(a_i\) independent copies of
\(L_i\mid L_i\ge u_i\). This follows by exposing only the
marked lengths first. It preserves the original Perron
endpoint factors and the condition on total class sizes.

For fixed factorial orders and any prescribed \(A>0\),
\(Y_i=O_{A}(\log N)\) except on probability \(O(N^{-A})\).
Indeed successive Poisson point probabilities at and beyond
\(u_i\) have ratio \(z_i/(m+1)\), at most \(1/2\) eventually.
On the \(O(\sqrt N)\) central total-run and class-visit
windows, subtracting \(Y_i=O(\log N)\) from the totals and
subtracting \(a_i\) from the visit count changes the local
mass by \(1+o(1)\), uniformly on bounded normalized windows,
by the same lattice local limit. Outside those windows,
the earlier Gaussian-in-total-run bound and the bounded
central local-limit amplitudes control the tails as before:
shortening each class by \(O(\log N)\) shifts the center by
\(o(\sqrt N)\). The event \(Y_i\) outside its logarithmic bound
is negligible even after summing all \(N\) possible values of
\(q\), choosing \(A\) large. In this comparison work after
dividing the marking factors by \(\prod_i(N\tau_i)^{a_i}\);
then all remaining combinatorial marking weights are bounded
by constants, regardless of whether \(N\tau_i\) tends to zero
or infinity.

The finite-chain ergodic law gives
\(q_{ib}/N\to(\pi_i/\bar\mu)|I_b|\) in probability in this
central window. If either endpoint is fixed, discarding
\(o(\sqrt q)\) end steps still gives it and leaves the same
periodic Riemann-sum factor in the numerator and denominator.
Taking the ratio with the unmarked total count yields
\[
 \frac{\mathbb E\prod_{i,b}(C_{ib})_{a_{ib}}}
      {\prod_i(N\tau_i)^{a_i}}
 \longrightarrow
       \prod_{i,b}\left(\frac{\pi_i}{\bar\mu}|I_b|\right)^{a_{ib}} .
\]
For bounded \(\theta_{i,N}\) these are the joint Poisson
factorial moments. The interval counts give the asserted
point processes: the total counts are tight, and the
limiting intensity does not charge fixed interval endpoints.
If a single \(\theta_{i,N}\to\infty\), the same first two
normalized moment limits show its exceedance count is
positive with probability tending to one.

## 2. Which class wins, and on which two integers

Let \(z_*=\max_i z_i\) and let \(\tau_*(u)\) be its run tail.
Set \(u_N=\min\{u\ge1:N\tau_*(u)\le1\}\).
Stirling gives \(u_N\sim\log N/\log\log N\). The tail at \(u\)
is \(z_*^u/(u!w_*)\,(1+O(1/u))\), so
\(N\tau_*(u_N+1)=o(1)\) and
\(N\tau_*(u_N-2)\to\infty\). If
\(N\tau_*(u_N)\ge u_N^{-1/2}\), then
\(N\tau_*(u_N-1)\to\infty\), and the maximum lies in
\(\{u_N-1,u_N\}\) with high probability. Otherwise
\(N\tau_*(u_N)=o(1)\) and the maximum lies in
\(\{u_N-2,u_N-1\}\) with high probability. This selection
is deterministic in \(N\).

Moreover, for any \(z_i<z_*\),
\(\tau_i(u)/\tau_*(u)=O((z_i/z_*)^u)\).
At \(u=u_N-2\) the largest tail has expected count at most
\(O(u_N^2)\), so every strictly smaller-tilt class has
no exceedance there with high probability, whereas the
largest-tilt classes do. Hence **all attaining runs come
from the maximal-tilt classes** with probability tending
to one. For a threshold with \(\theta_{i,N}\to\theta_i\),
the exact void probability tends to \(\exp(-\sum_i\theta_i)\).
There is no claim of a single nonlattice Gumbel limit.
