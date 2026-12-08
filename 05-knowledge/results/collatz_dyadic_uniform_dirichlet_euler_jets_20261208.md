# Collatz doubling and the uniform Dirichlet Euler-jet bound

**Status.** The dyadic inversion, chart bounds, and fixed-character equivalence below are proved. The polynomial bound follows from the established Dirichlet GRH estimate, not from Collatz. This does not independently prove Dirichlet GRH or establish GRH for arbitrary automorphic L-functions. See [Sutherland's Lean verification](https://math.mit.edu/~drew/shortgrh/) for the Dirichlet theorem's scope.

This extends [the Euler-jet row energy](signed_transports_and_arithmetic_readouts_20261208.md#4-dirichlet-grh-as-one-euler-jet-row-energy), [the tournament character relay](dirichlet_grh_tournament_character_relay_20261208/README.md), and [the separation of erasure from phase selection in Collatz](collatz_27_erasure_prime_clock_selector_20261208/README.md).

## 1. An exact transfer from the doubling scale, not from orbit behavior

For a fixed primitive Dirichlet character \(\chi\) (also allow the zeta case), let
\[
\Psi_\chi(x)=\sum_{n\le x}\Lambda(n)\chi(n),\qquad
\Delta_\chi(x)=\Psi_\chi(2x)-2\Psi_\chi(x),
\]
with \(\chi=1\) for zeta. Write \(c_\chi=1\) for zeta and \(0\) otherwise. The ordinary fixed-character prime number theorem gives \(\Psi_\chi(x)/x\to c_\chi\). Thus for every real \(x\ge1\)
\[
\Psi_\chi(x)-c_\chi x=-\sum_{j\ge0}2^{-j-1}\Delta_\chi(2^jx),
\]
as a telescoping limit, and absolutely convergently if the increments have any uniform-in-\(x\) power saving. Indeed \(\Psi_\chi(2^{j+1}x)/2^{j+1}-\Psi_\chi(2^jx)/2^j=2^{-j-1}\Delta_\chi(2^jx)\). In particular
\[
|\Delta_\chi(x)|\ll_\chi \sqrt{x}\log^2(2x)
\quad\Longleftrightarrow\quad
|\Psi_\chi(x)-c_\chi x|\ll_\chi \sqrt{x}\log^2(2x).
\]
The backward direction uses only a geometric sum with ratio \(2^{-1/2}\) and a quadratic factor in the level index. Both implications persist with a bound \(O_{\chi,\epsilon}(x^{1/2+\epsilon})\) for every \(\epsilon>0\).

The even Collatz branch \(n\mapsto n/2\) supplies the scale \(x\mapsto2x\), and the factor 2 in \(\Delta_\chi\) subtracts the density main term exactly. All even \(n\) of nonzero von Mangoldt weight are powers of two, so the prime-2 part changes \(\Delta_\chi(x)\) by only \(O(\log(2x))\). The bound to prove is cancellation between **odd prime powers in two neighboring ranges**, not cancellation on the even branch. In the [Bernstein–Lagarias conjugacy](https://websites.umich.edu/~lagarias/doc/bernstein.pdf), parity words partition residue classes modulo \(2^k\); counting classes with Haar weight does not control the prime weights on those classes.

A hostile control makes this distinction exact. Fix \(x\) large. By quadratic reciprocity, CRT and Dirichlet's theorem, choose primes \(q_+,q_->2x\), both \(1\bmod 24\), with \((p/q_+)=+1\) for every prime \(p\le2x\), and \((p/q_-) = +1\) for \(p\le x\), \(-1\) for \(x<p\le2x\). For each \(p\ge5\) prescribe a nonzero square or nonsquare residue for \(q_\pm\bmod p\). The two characters agree at 2, at 3, and at every prime in the old head. In the new band all higher prime powers still agree because their bases lie below \(x\). Consequently their dyadic differences differ by exactly \(2\sum_{x<p\le2x}\log p\), of order \(x\); in fact \(\Delta_{\chi_+}(x)=o(x)\) and \(\Delta_{\chi_-}(x)=-2x+o(x)\), by the prime number theorem. This is not a fixed-character counterexample (the conductors depend on \(x\)). It rules out a conductor-blind estimate from the old-head data and the Collatz multipliers alone.

## 2. One estimate that really is uniform in the Euler cutoff

Set \(s(v)=\tfrac12+\tfrac32\sqrt{1-v}\), with the branch positive at \(v=0\). Use the conjugate pair of completed functions as in the [row-energy note](signed_transports_and_arithmetic_readouts_20261208.md#4-dirichlet-grh-as-one-euler-jet-row-energy), or \(\xi\) for zeta. Write the log derivative as \(C(s)-M(s)\), where \(C\) is the known archimedean/conductor log derivative and \(M\) is the arithmetic series. For a nonprincipal pair take
\[
M_X(s)=\sum_{n\le X}\Lambda(n)(\chi(n)+\bar\chi(n))n^{-s}.
\]
For zeta take \(M_X(s)=\sum_{n\le X}\Lambda(n)n^{-s}-\int_1^X u^{-s}\,du\) and include \(1/s\) but not \(1/(s-1)\) in \(C\). Thus \(C-M_X\) converges to the desired completed log derivative for \(\Re s>1\). Define
\[
G_X(v)=-s'(v)(C(s(v))-M_X(s(v)))=\sum_{k\ge0}g_{k,X}v^k,\qquad
P_{N,X}(z)=\sum_{k=0}^N\binom Nk(z-1)^k g_{k,X}.
\]
The exact binomial generating identity is
\[
\sum_{N\ge0}P_{N,X}(z)w^N
=\frac{1}{1-w} G_X\!\left(\frac{w(z-1)}{1-w}\right).
\]
For \(|z|=1,\ |w|\le r<1\), write \(y=(1-wz)/(1-w)\) and \(h=1-r\). From \(|y-1|\le r(|y|+1)\),
\[
4(\Re\sqrt y)^2=(|y|+1)^2-|y-1|^2
   \ \ge\ (1-r^2)(|y|+1)^2.
\]
The chart therefore stays strictly in \(\Re s>1/2\), with \(\Re s-1/2\gg\sqrt h\), and \(|s|\ll h^{-1/2}\). Also
\[
\frac{1}{|1-w|\sqrt{|y|}}
    =\frac{1}{\sqrt{|1-w||1-wz|}}\le h^{-1},\qquad
\frac{1+|s|}{|1-w|\sqrt{|y|}}\ll h^{-1}.
\]
The second inequality uses \(1+|s|\ll 1+\sqrt{|y|}\).

Assume the square-root dyadic estimate of §1. By its inversion and partial summation, for \(d=\Re s-1/2>0\), uniformly in \(X\ge1\),
\[
|M_X(s)|\ll_\chi (1+|s|)(1+d^{-3}).
\]
The boundary term is bounded using \(\sup_{u\ge1}u^{-d}\log^2(2u)\ll1+d^{-2}\); the integral is bounded using \(\int_1^\infty u^{-1-d}\log^2(2u)\,du\ll1+d^{-3}\). In the zeta case this is partial summation with \(\Psi(x)-x\), up to the constant from the lower endpoint. The elementary gamma log derivative bound in \(\Re s\ge1/2\) is \(O_\chi(1+\log(2+|s|))\). These estimates also hold if the head is formed from whole Euler factors \(p\le X\): the difference from \(n\le X\) consists only of \(p^k>X\) with \(k\ge2\), absolutely bounded by \(O(1+d^{-2})\) via \(\sum_{n\ge2}(\log n)n^{-1-2d}\).

Since \(s'(v)=-(3/4)/\sqrt y\), the generating function is \(O_\chi(h^{-5/2})\) on the stated polydisk boundary. Cauchy with \(r=1-1/(N+1)\), then Parseval on \(|z|=1\), gives
\[
\boxed{\sup_{X\ge1}\|P_{N,X}\|_{\ell^2(\text{coefficients})}\ll_\chi (N+1)^{5/2}.}
\]
This is simultaneous in cutoff and row degree, not just a separate asymptotic for each finite Euler product.

Conversely, any uniform subexponential bound on those rows implies the same bound for the untruncated row by coefficientwise convergence at \(s=2\). The [row-growth formula](signed_transports_and_arithmetic_readouts_20261208.md#4-dirichlet-grh-as-one-euler-jet-row-energy) then gives critical-line confinement. The known Dirichlet result supplies the square-root input (via the standard explicit formula, e.g. [Montgomery–Vaughan, *Conditional estimates*](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/17.0_pp_419_451_Conditional_estimates.pdf#page=7)), so the boxed uniform bound follows for every fixed Dirichlet character in this normalization. The same implication from the dyadic estimate to the row bound works for an analogous folded L-function given its archimedean bounds and a square-root estimate for its own log-derivative coefficients. That square-root input is precisely what the Collatz mechanism does not furnish.

## 3. An unconditional diagonal: three binary cutoff bits per row

The same chart calculation makes the increasing-cutoff transfer quantitative without GRH. Since \(|y|\ge(1-r)/(1+r)\), the bound in §2 gives \(\Re\sqrt y\ge\sqrt{(1-r)/(1+r)}\). At \(r=1/2\) this gives
\[
\Re s\ge \sigma_*=(1+\sqrt3)/2 >1 .
\]
The chart prefactors are bounded there. Absolute convergence gives \(|M(s)-M_X(s)|\ll X^{1-\sigma_*}\log(2X)\), also for zeta with the integral correction (the missing integral is \(O(X^{1-\sigma_*})\)). If \(M_X\) instead uses whole Euler factors, its omitted terms have \(p>X\), so the same absolute estimate applies. Cauchy at \(r=1/2\) and Parseval give
\[
\|P_N-P_{N,X}\|_{\ell^2}\ll 2^N X^{1-\sigma_*}\log(2X).
\]
In particular \(X_N=2^{3N}\) makes the error \(O((N+1)2^{-cN})\) with \(c=(3\sqrt3-5)/2>0\). There is no zero hypothesis in this estimate. The sequence \(P_{N,2^{3N}}\) has subexponential energy if and only if the exact rows do: subtract their exponentially small difference and apply the triangle inequality in both directions. Thus one can replace the two-parameter limit by this explicit dyadic diagonal, or aim at the stronger uniform bound in §2. The diagonal transfers approximation, not cancellation; it does not furnish the needed bound on the rows themselves.
