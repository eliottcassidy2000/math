# Erdős 50: one-sided spikes at lacunary totient kernels

November 29, 2026, conjectures.io overnight session. [Target](https://conjectures.io/problems/erdos50-erdos-50).
This proves a pointwise exclusion and builds explicit infinite prime-coded families of excluded arguments. It does **not** exclude a positive finite derivative at an arbitrary argument, and is not a Lean submission.

## 1. A uniform lower bound tied to a finite prime kernel

Write \(G\) for the distribution of \(\varphi(n)/n\), and \(t_D=\varphi(D)/D\) for squarefree \(D\). If \(0<\delta<1/2\) and \(P^+(D)\le 8/\delta\), then for an absolute \(c>0\),
\[
G(t_D)-G(t_D(1-\delta))\ge
\frac{c}{\varphi(D)\log(1/\delta)}.
\tag{1}
\]
This is a lower bound, not an improvement to [Toulmonde's detailed local asymptotics](https://www.impan.pl/shop/en/publication/transaction/download/product/83896); those are sharper on their domain. The advantage here is that the elementary bound only requires a cap on the largest prime, not the size of \(D\).

Use independent Bernoulli \(B_p\), with success \(1/p\), and \(Z=\prod_p(1-1/p)^{B_p}\). CRT gives the finite model. For the infinite passage, mean omitted logarithmic weight is at most \(\sum_{p>y}2/p^2\), both in this model and for the uniform integer in \([1,N]\), since divisibility by \(p\) then has probability at most \(1/p\). The distribution has no atoms: finite products for distinct subsets are distinct by taking the largest prime in their symmetric difference and looking at its valuation, after cancelling shared factors. Conditional on all bits after \(y\), the largest atom from the finite product is at most \(\prod_{p\le y}(1-1/p)\to0\). This also allows either strict or non-strict inequalities in the CDF.

Put \(y=8/\delta\). The event specifying the kernel \(D\) on all primes up to \(y\) has mass \(\varphi(D)^{-1}\prod_{p\le y}(1-1/p)\). Independently the expected omitted log weight is at most \(2/\lfloor y\rfloor<\delta/2\). With probability at least \(1/2\) it is less than \(\delta\), in which case \(t_D(1-\delta)<Z\le t_D\). Mertens's product estimate proves (1).

## 2. Right spikes below the prime-product centers

For a fixed \(x\in(0,1)\) take squarefree \(D_j\) with \(t_{D_j}>x\) and \(\Delta_j=t_{D_j}-x\to0\). If \(\delta_j=\Delta_j/t_{D_j}\) meets the prime cap in (1), then
\[
\frac{G(x+\Delta_j)-G(x)}{\Delta_j}\ge
\frac{c}{\Delta_j\varphi(D_j)\log(1/\delta_j)}.
\]
In particular a subsequence with \(\Delta_j\varphi(D_j)\log(1/\delta_j)\to0\) makes the upper **right** derivative infinite. The analogous finite-kernel spike at \(t_D\) itself is on the **left**. This illustrates why merely classifying exact finite kernel labels does not classify the one-sided behavior of their limit points.

A necessary exclusion zone follows: if the right derivative at \(x\) exists and is finite, then for all sufficiently close centers above \(x\) satisfying the prime cap, \(\Delta\varphi(D)\log(1/\Delta)\) is bounded below by a positive constant depending on \(x\). The finitely exact center case is handled instead by the left slope.

The strongest version of this test needs unusually good approximants. For instance at rational \(x=a/b\) not equal to any finite product, a distinct center has \(\Delta\ge1/(bD)\); for \(\Delta\to0\) with \(t_D\to x>0\), \(\Delta\varphi(D)\log(1/\delta)\to\infty\). So this particular vanishing-product test cannot settle those points, for example \(3/5\): after taking 5 the required ratio is \(3/4\), not among the four products from 2 and 3.

## 3. Infinite, dense, explicitly prime-coded examples

Choose any finite seed kernel, and append primes \(q_1,q_2,\ldots\) so that \(q_{j+1}>16q_j\) and \(q_{j+1}>D_j^{\,j+2}\), where \(D_j\) includes the seed and all chosen primes through \(q_j\). Set \(x=\lim_j t_{D_j}\). The positive deficit satisfies
\[
\frac1{q_{j+1}}\le\delta_j
=1-\prod_{i>j}(1-1/q_i)
\le\frac{16}{15q_{j+1}}.
\]
Thus the cap holds, and (1) gives, for every fixed \(\beta>0\),
\[
\limsup_{h\downarrow0}\frac{G(x+h)-G(x)}{h^\beta}=\infty.
\]
Indeed along \(h=\Delta_j\) the quotient is bounded below by a fixed multiple of \(q_{j+1}^\beta/(D_j\log q_{j+1})\), which diverges even for the slowest allowed choices. The approximants also show that \(x\) is Liouville: \(0<t_{D_j}-x \le 2D_j^{-j-2}\), which first excludes rationality and then excludes algebraic irrationality by Liouville's inequality. The centers themselves are dense: after fixing an arbitrarily small bound on each multiplicative step, take successive large primes until the product passes any prescribed level; divergence of the reciprocal-prime sum guarantees a crossing. Seeds and a sufficiently large first appended prime put limits in any prescribed open interval.

In fact there are continuum many in every interval: at each node offer two possible next primes \(q<Q\) with \(Q>4q\), both meeting the growth conditions. Even after all subsequent choices the two relative deficits lie in \([1/q,16/(15q)]\) and \([1/Q,16/(15Q)]\), which are disjoint. Different binary addresses give different limits. More generally for any prescribed \(\eta(h)>0\) tending to zero, choose each next prime sufficiently large that \(\eta(h)\le \varphi(D_j)^{-2}\) for all possible deficits \(h\le 2/q_{j+1}\); then the right increment times \(\log(1/h)/\eta(h)\) is unbounded. This is an explicit moving-kernel certificate, not just a category argument.

For comparison a simpler nonconstructive corollary of the classical theory is that on a residual subset of \((0,1)\), **both** upper one-sided derivatives are infinite and both lower one-sided derivatives are zero. For each \(M,k>0\), the existence of some increment on the given side with \(0<h<1/k\) and quotient greater than \(M\) is open by continuity. It is dense by the dense finite kernels and (1): for the right side put the argument just left of a center, for the left side put it at the center. Likewise quotient less than \(1/M\) gives an open dense set, since the classical singularity theorem supplies derivative-zero points of full Lebesgue measure inside every interval. Intersect these sets over integer \(M,k\). Neither full Lebesgue measure of derivative-zero points nor residual oscillation resolves the original universal question.

The research link to the repository's prime charts and Collatz parity cylinders is the distinction between an exact finite address and limits carrying the same finite addresses. Here all bits after the selected guard are genuinely independent in the limiting model; no corresponding independence is assumed for actual Collatz itineraries.

`node replay.js` checks 65,536 finite reduced labels, exact CRT weight, and an interval guard using integer arithmetic.
