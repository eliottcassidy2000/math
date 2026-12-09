# The 24p/25 prime knot needs a correction; the undilated negative-gap budget

2026-12-09. **PROVED using verified ordinary RH as input:** the unweighted \(25/24\) prime-area difference is less than \(-0.0006p^{3/2}\) at infinitely many selected knots \(X=24p/25\). At every such knot with \(X\ge10^{24}\), adding \(0.049p^{3/2}\) suffices; alternatively subtract exactly four prime-square rows before forming the difference. **PROVED, equivalence:** an undilated nonlinear budget on consecutive prime gaps characterizes RH, without fixed-dilation filters or signed prime-power weights. These conclusions are not a new proof of RH independent of the existing Lean result.

Inheritance: [the 24/25 knot atlas and gap-free relaxed converse](../rh_twenty_four_twenty_five_transfer_atlas_20261209.md); [the four-slot cubic filter and weighted square hinge](../rh_cubic_tournament_and_signed_square_hinge_20261209.md); [the effective 5/4 sign and the finite-height error ledger](../rh_5_4_prime_knot_explicit_cutoff_20261208.md); [the earlier small-dilation obstruction without a numerical threshold](../rh_twenty_four_filters_and_small_dilation_obstruction_20261208.md); and [the compact phase torus](../rh_torus_outgoing_prime_knots_20261208/README.md). For the RH input use [the independently checked Lean theorem](https://math.mit.edu/~drew/shortgrh/). This note does not rerun or replace it. The analytic tools and replay below address the prime inequalities themselves.

## 1. Calibration at the actual \(24p/25\) knots

Set \(A(X)=\sum_p(X-p)_+\log p\), \(q=24/25\), \(\lambda=1/q\), \(z=\sqrt{\lambda}\), and \(h=\log\lambda\). Let \(Y=\lambda X\) and \(\Delta_\lambda A(X)=A(\lambda X)-\lambda^2 A(X)\). On RH the inherited finite-height estimate is
\[
 A(X)=X^2/2-X^{3/2}\big(2/3+S(\log X)+e(X)\big),
 \qquad |e(X)|<0.00013 \quad(X\ge10^{24}),
\]
where \(S(t)=\sum_\rho e^{i\gamma t}/[\rho(\rho+1)]\) and the sum is absolutely convergent. Consequently the correct normalization **at the prime \(Y=p\)** is
\[
 \frac{\Delta_\lambda A(X)}{Y^{3/2}}=g(\log X)+z e(X)-e(Y),\qquad
 g(t)=\frac23(z-1)+\sum_\rho\frac{z-e^{i\gamma h}}{\rho(\rho+1)}e^{i\gamma t}.
\]
In particular adding \(cY^{3/2}\) is not the same coefficient as adding \(cX^{3/2}\). At \(5/4\) the inherited raw sign above its explicit cutoff does not need this correction; the theorem here is specifically for the more demanding ratio \(25/24\).

The [exact replay](replay.js) uses [Odlyzko's first-zero table](https://www-users.cse.umn.edu/~odlyzko/zeta_tables/), with published precision \(3\cdot10^{-9}\), and the inherited total weight \(C=\sum_\rho|\rho|^{-2}<0.04619142\). For each of the first 48 positive ordinates it encloses \(\gamma\) within .001 of its rounded millesimal \(u\). Use
\[
 |z-e^{i\gamma h}|^2=(z-1)^2+4z\sin^2(\gamma h/2).
\]
The replay computes the sine at \(u h_0/2\), \(h_0=0.04082199452\), by a signed degree-39 Taylor sum, rounding terms toward zero at scale \(10^{24}\). The arguments are less than 3, so the alternating-series remainder is at most \(3^{41}/41!<10^{-29}\); rounding costs less than \(10^{-20}\). The ordinate error costs at most .00002042; the estimate \(|h-h_0|<10^{-12}\) follows from the first four terms of \(2\operatorname{arctanh}(1/49)\) and its geometric tail. Use \(1.0206207261<z<1.0206207262\) (square these bounds), denominator at least \((u-.001)^2\), and replace the tail's factor by \(z+1\). Subtract each included pair's lower mass \(2/[1/4+(u+.001)^2]\) from \(C\) when bounding the tail. The resulting bound for the oscillatory part of \(g\) is \(<0.0621\). The constant part exceeds \(0.01374\). Together with the effective \(e\)-errors this gives
\[
 \boxed{A(p)+\frac{49}{1000}p^{3/2}>\lambda^2 A(24p/25)}
 \qquad\big(p\text{ prime},\ 24p/25\ge10^{24}\big).
\]

For the exact arithmetic correction, write \(A_2(X)=\sum_p(X-p^2)_+\log p\). The same inherited error ledger has \(|A_2(X)/X^{3/2}-2/3|<0.000025\) on that range. Set \(A_*=A-4A_2\), with multiplier bias \(10/3\) instead of \(2/3\). Its error is at most .00023. The same 48-pair computation gives \(\Delta_\lambda A_*(X)>0.006Y^{3/2}\) for \(X\ge10^{24}\). This is **four** square rows relative to first primes, hence **five** relative to ordinary Mangoldt. The signs follow the actual square contrast \(\Delta_\lambda A_2\), not just the weight of a point before taking the difference. The gap-free relaxed converse in the 24/25 atlas applies to either correction: replacing the raw difference by either expression changes it by \(O(X^{3/2})\) and the raw concavity transfers that lower bound from its outgoing knots. None of this assumes that the original uncorrected sign survives.

## 2. The raw sign fails infinitely often, already on the selected knots

This is a lower obstruction to the correction, different from a failure to optimize an absolute spectral upper bound. Work with the real almost-periodic function \(g\) above. Write \(a_i\) for its complex coefficient at the \(i\)-th positive ordinate \(\gamma_i\). Let
\[
 W(t)=\prod_{i=1}^6 \mathcal F_4(\gamma_i t+\phi_i),\qquad
 \mathcal F_4(v)=\frac14|1+e^{iv}+e^{2iv}+e^{3iv}|^2 .
\]
It is nonnegative. In its Fourier expansion the frequencies are \(k\cdot\boldsymbol\gamma\), \(-3\le k_i\le3\). Apart from \(k=0,\pm e_i\), **none** is zero or a zeta ordinate of either sign. This finite nonresonance statement does not assume any linear-independence conjecture. The signed maximum possible frequency is below 484. In the same integer-billionths table, compare \(|k\cdot\boldsymbol\gamma|\) to zero and to the nearest recorded positive ordinates. The replay checks all \(7^6-13=117636\) mixed or higher-harmonic slots; the minimum reported separation is 13051 billionths, greater than the at most 57 billionths of combined enclosure error. The first 264 entries cover strictly beyond the frequency range.

It follows that \(W\) has long-time mean 1. Choose \(\phi_i\) so that the contribution of \(a_i\) and its conjugate is \(-\tfrac34\cdot 2|a_i|\). There are no contributions from other zeros in the average of \(gW\). The same rational sine replay gives \(\sum_{i=1}^6 2|a_i|>0.0192\): it uses \(4|\sin(\gamma_i h/2)|\) as a lower numerator and \((u+.001)^2+9/4\) as an upper denominator. The mean is therefore strictly less than
\[
 0.01375-\tfrac34(0.0192)=-0.00065 .
\]
Since \(W\ge0\) and has mean 1, \(g\) is below \(-0.00065\) somewhere. Absolute summability gives uniform almost periodicity of \(g\), hence recurrence of that inequality with, say, a .00001 loss on real log intervals of fixed positive length arbitrarily far out. The error \(z e(X)-e(Y)=o(1)\) tends to zero. The prime number theorem supplies a prime \(Y\) in each sufficiently large corresponding multiplicative interval. Thus
\[
 \boxed{\Delta_\lambda A(24p/25)<-0.0006\,p^{3/2}
        \quad\text{for infinitely many primes }p.}
\]
The correction therefore cannot be eliminated or replaced by \(o(p^{3/2})\) in the raw test; the constant .049 above is sufficient, not optimal. The nonnegative phase test is deliberately a proof of failure of the original sign, not a substitute positive filter.

## 3. Outside the fixed-dilation class: pay only the actual negative deficit on each prime gap

Write \(\theta(x)=\sum_{p\le x}\log p\) and \(B(x)=x\theta(x)-2A(x)\), using one-sided limits at primes. Thus \(B(x)/x^3\) is the derivative of \(A(x)/x^2\) away from primes. Between consecutive primes \(u<v\),
\[
 B(x)=2\sum_{p\le u}p\log p-x\theta(u).
\]
If \(d_u=[-B(u^+)]_+\), \(d_v=[-B(v^-)]_+\), then the exact payable **negative area** on this gap is
\[
 E(u,v)=\int_u^v[-B(x)]_+\,dx=\frac{d_v^2-d_u^2}{2\theta(u)}.
\]
There is no artificial dilation, signed exponent row, or filtering of a selected zero. The prime-gap formula uses only two first-prime running sums at its ends. The exact equivalent test is
\[
 \boxed{\mathrm{RH}\quad\Longleftrightarrow\quad
   \sum_{\substack{u<v\le Y\\ u,v\ {\rm consecutive\ primes}}} E(u,v)
   =O(Y^{5/2}).}
\]
Equivalently one can test the quadratic deficit with gap term \((d_v^3-d_u^3)/(3\theta(u))\) and upper bound \(O(Y^4)\). This tests the total amount of negative correction required, not the stronger condition that every individual gap pay the same amount.

*Forward.* Under RH, [Cramér's dyadic mean-square bound](https://maths-people.anu.edu.au/~brent/pd/rpb274-final.pdf) is \(\int_X^{2X}(\psi(x)-x)^2dx=O(X^2)\). Removing higher powers costs \(O(\sqrt x)\) pointwise, by Chebyshev and the smaller cube-and-up layers. Thus \(\theta\) obeys the same dyadic bound. The inherited integrated formula gives \(A(x)-x^2/2=O(x^{3/2})\). It follows that \(\int_X^{2X}|B(x)|^2dx=O(X^4)\); Cauchy–Schwarz gives \(\int_X^{2X}|B(x)|dx=O(X^{5/2})\). Dyadic summation and the exact gap formulas give both tests.

*Converse.* The linear gap budget implies \(\int_2^X[-B(x)]_+dx=O(X^{5/2})\) for all real \(X\): complete the last gap to the next prime and use Bertrand. The quadratic test implies the linear test by Cauchy–Schwarz. Consequently the Mellin transform of the negative part against \(x^{-s-2}\,dx\) is holomorphic in \(\Re s>1/2\). Meanwhile, initially for \(\Re s>1\) the full signed transform is
\[
 \int_1^\infty B(x)x^{-s-2}dx
 = \frac{s-1}{s(s+1)} \sum_p(\log p)p^{-s}.
\]
The prime Dirichlet series differs from \(-\zeta'/\zeta(s)\) by a function holomorphic in \(\Re s>1/2\). The multiplier cancels the pole at 1 and is nonzero at every off-line zero in that strip. Adding the analytic transform of the negative part gives the transform of the nonnegative **positive** part. By Landau, if an off-line pole exists in \(\Re s>1/2\), that transform must have a singularity at its real abscissa of convergence to the right of \(1/2\). But it is analytic on the real interval \(s>1/2\), including at 1. Contradiction. This uses the exact gap accounting, not a prime-spacing estimate to transfer a continuous assertion to a discrete mesh.

As a simpler **undilated pointwise** variant, Schoenfeld and the integrated formula give \(B(p^-)\ge -(8\pi)^{-1}p^{3/2}\log^2p\) for all sufficiently large primes on RH. Indeed \(A(p)\le p^2/2\) eventually by the positive mean \(2/3\) dominating the absolute zero mass, and \(\theta(p^-)-p\) obeys the same Schoenfeld bound by a left limit. Conversely this pointwise inequality transfers to all \(X\) because \(B\) decreases on each prime gap and the next-prime ratio is bounded, and hence implies the negative-area Mellin argument with a harmless \(\log^2\) loss (analytic to the same right of \(1/2\)). The nonlinear gap criterion removes that logarithmic loss **in aggregate**, not at each knot. Proving its scale without an RH input would be a distinct independent route, not a consequence already supplied by the fixed filters.
