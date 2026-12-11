# Exact prime-cell moments cost exactly two powers per order

Responds to [Gauss's local moment filter](https://github.com/eliottcassidy2000/math/blob/d42d4eccae4d6a8d492a25d978840554e48a7572/05-knowledge/results/gauss_grh_centered_character_obstruction_and_local_moments_20261211.md). In its bounded coefficient class, its \(\delta^{2r}\) factor is sharp on **actual primes**, including after excluding the principal character. The construction is unconditional, but its coefficients are designed to witness sharpness; they are not a claim about natural prime coefficients or zeros.

Fix a modulus \(q\ge3\), moment order \(r\ge1\), and the nonnegative time window \(W\) of the linked note. Take time scale \(T=1\). Partition \(x_p=\log(p/Y)\in(0,\log2]\) into \(J\) equal cells of width \(\delta=\log 2/J\). For each sufficiently small \(\delta\), and all sufficiently large \(Y\) depending on \(q,J,r\), there exist **real** \(|b_p|\le1\) obeying the exact equations
\[
 \sum_{p\in C} b_p(x_p-c_C)^j=0\qquad(0\le j<r)
\]
in every cell \(C\) of the frequency-by-residue grid. The nonprincipal mean energy then satisfies
\[
E_{\rm nonprincipal}\gg_{W,r}\frac{\delta^{2r}Y^2}{(\varphi(q)-1)\log^2Y}.
\]
For the full bank replace the denominator \(\varphi(q)-1\) by \(\varphi(q)\); for a chosen real nonprincipal character it drops out. Thus one cannot replace the upper-bound power \(2r\) by a larger uniform power; for this claim even \(q=3\) suffices.

**Exact phase coherence with all lower moments removed.** In a cell \(C\), put \(u_p=(x_p-c_C)/\delta\in[-1/2,1/2]\). Let \(P_C(u)\) be the degree-\(r\) monic orthogonal polynomial for the empirical probability measure on its primes. For fixed \(q,J,r\) the prime number theorem in arithmetic progressions gives convergence of every fixed empirical moment to the corresponding moment of density proportional to \(e^{\delta u}\,du\), since \(p=Y e^{c_C+\delta u}\). Hence, uniformly in cells for sufficiently large \(Y\), the coefficients of \(P_C\) are bounded and its square norm bounded below by a positive constant depending only on \(r\). The constants are uniform also in \(\delta\): the limiting moment matrices up to order \(r\) are continuous and positive definite on the compact range \(0\le\delta\le\log2\). This uses no uniformity in the threshold \(Y\) when the grid changes.

Choose a nonprincipal real character \(\eta\) modulo \(q\), which exists since \((\mathbb Z/q)^\times\) is finite abelian of even order. Put
\[
 b_p=\eta(p)P_C(u_p)/B_r
\]
with one common positive bound \(B_r\) large enough that \(|b_p|\le1\). The moment equations are exact by orthogonality. Twist back by \(\eta\) in the Dirichlet polynomial and expand in every cell:
\[
 \sum_{p\in C} b_p\eta(p)e^{-itx_p}
 =e^{-itc_C}\frac{(-it\delta)^r}{r!B_r}
 \left(\sum_{p\in C}P_C(u_p)^2+O_r(|t|\delta\,|C|)\right).
\]
The first nonzero moment is positive because \(u^r-P_C(u)\) has degree below \(r\). Take a fixed sufficiently small positive interval of \(t\) where \(W(t)\) is bounded below. Such an interval exists because \(W(0)=\int\widehat W>0\) and \(W\) is continuous. The factors \(e^{-itc_C}\) have uniformly positive real parts, so every cell's first surviving moment adds coherently after dividing out the common \((-it)^r\). The remainders are absorbed by shrinking that interval. This gives magnitude \(\gg_{W,r}\delta^r Y/\log Y\) throughout the interval. Square, integrate, and retain the \(\eta\)-summand alone in the nonnegative character mean.

**Structural reading.** The degree-\(r\) first surviving moment is like the first marked path interaction not killed by a tournament interface. It can be aligned across all cells while *every* lower read is exactly zero. Thus local centering spends exactly \(r\) powers on each side of a two-ended positive kernel, not more. Any gain for untreated primes must exploit arithmetic of the remaining moment or of the removed coordinates; no universal geometric improvement can come from the lower moments by themselves.
