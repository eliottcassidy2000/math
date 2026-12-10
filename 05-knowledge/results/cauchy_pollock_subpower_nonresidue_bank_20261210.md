# A subpower prime bank and a superpolylogarithmic Pollock-model denominator gap

**Result.** Fix \(\eta,\epsilon>0\). For some \(\sigma>0\) and all large \(Q\), a deterministically constructible bank of \(O_{\eta,\epsilon}(Q^\eta)\) odd primes, all \(\ll_\epsilon Q^{1/(4\sqrt e)+\epsilon}\), contains at least \(1+\lfloor Q^\sigma\rfloor\) primes \(p\) with \((\Delta/p)=-1\) for **each** integer \(-Q\le\Delta<0\). The bank can also be chosen with \(\log\prod p\ll_{\eta,\epsilon}Q^\eta\). In particular, there is a single unbounded sequence of locally integrally soluble deficit-one norm–product models for which \(D/m\) exceeds every fixed power of \(\log m\), if a rational solution exists. This is a denominator bound, not an integral or rational Hasse counterexample for Pollock's five-tetrahedron conjecture.

This replaces the positive-power-size bank in [Heraclitus's simultaneous erasure multicover](https://github.com/eliottcassidy2000/math/commit/acd44f8859c27f5856e37ee14f2041fb4ab89402) and [Parmenides's witness cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1796927186797199). The new point is to apply the uniform nonresidue theorem only to the small exceptional set left by a common first bank.

## 1. The common bank leaves subpower many exceptional cores

Fix a sufficiently large integer \(k\), put \(x=Q^{1/k}\), and let \(\mathcal P\) be the odd primes in \((x/2,x]\). Its size \(T\asymp_k x/\log Q\) by the prime number theorem. The test set \(\mathcal N\) consists of products of exactly \(k\) distinct members of \(\mathcal P\). These are distinct odd squarefree integers \(\le Q\), and
\[
 J=|\mathcal N|={T\choose k}\gg_k Q/(\log Q)^k.
\]
For a squarefree \(1\le d\le Q\), define \(A(d)=\sum_{n\in\mathcal N}(-d/n)\), with Jacobi symbols. If at most \(b\) primes of \(\mathcal P\) have symbol other than \(+1\), at most \(b{T-1\choose k-1}\) products contain such a prime. Each product symbol can differ from \(+1\) by at most 2, so
\[
 A(d)\ge J(1-2kb/T).
\]

Let \(r\ge0\) be the desired erasure budget and \(L=r+\lfloor\log_2 Q\rfloor\). Call \(d\) exceptional if there are at most \(L\) primes in \(\mathcal P\) with symbol \(-1\). Another at most \(\log_2 Q\) have symbol zero, so \(A(d)\ge J/2\) at every exceptional \(d\) when \(r\le x/(\log Q)^2\) and \(Q\) is large relative to \(k\).

For clarity, [Heath-Brown's quadratic large sieve, Theorem 1](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/72/3/108575/a-mean-value-estimate-for-real-character-sums) bounds the sum of \(|A(d)|^2\) over squarefree \(d\le Q\) by \(\ll_\nu Q^{1+2\nu}J\), for any fixed \(\nu>0\). Indeed write \(d=e m\) with \(e\in\{1,2\}\), \(m\) odd squarefree. Take coefficients \(a_n=1_{\mathcal N}(n)(-e/n)\) in the symbol \((m/n)\) version, or split \(n,m\bmod4\) and apply reciprocity if the sieve is written with \((n/m)\). In both cases the coefficient squared norm is at most \(J\), and both lengths are \(\le Q\). Therefore the number of exceptional cores is
\[
 \ll_{k,\nu}Q^{2\nu}(\log Q)^k\ll_{k,\gamma}Q^\gamma
 \qquad\text{for every fixed }\gamma>0.
\]
This is where squarefree products are essential: expanding a power of one prime sum without removing repetitions does not directly have the squared norm \(J\).

## 2. Patch only the exceptional cores; then restore square factors and erasures

For each exceptional \(d\), take \(L+1\) distinct odd \((-d/\cdot)\)-nonresidue primes. These may be found by finite ascending search with the stated cutoff. In fact the quadratic character of \(\mathbb Q(\sqrt{-d})\) is nonprincipal, has fundamental conductor \(\le4d\), and its even modulus can be padded by a power of two into \((8Q,16Q]\), without changing any odd prime value. [Paul Pollack's Theorem 1.1](https://www.pollack-math.net/hudson.pdf#page=2) then provides \(>Q^\kappa\) such primes up to \((16Q)^{1/(4\sqrt e)+\epsilon}\), with fixed \(\kappa(\epsilon)>0\). Assume \(r\le Q^\kappa/2\) so the quota is available. The union of all patches and the first bank has size
\[
 O_{k,\gamma,\epsilon}\!\left(Q^{1/k}/\log Q+(r+\log Q)Q^\gamma\right).
\]
Take \(k\) large so that \(1/k<\min(\eta/4,1/(4\sqrt e)+\epsilon)\), set \(\gamma=\eta/4\), and take \(0<\sigma<\min(\kappa/2,1/(2k),\eta/4)\). With \(r=\lfloor Q^\sigma\rfloor\), even the logarithm of the prime product is \(O_{\eta,\epsilon}(Q^\eta)\). Determinism here means finite Legendre tests and ascending prime enumeration, not a subpower runtime bound.

Given \(\Delta=-d a^2\) with squarefree \(d\), one loses only the primes dividing \(a\) when restoring the square factor, at most \(\lfloor\log_2 Q\rfloor\). Every core had \(L+1\) distinct witnesses before this loss, and thus at least \(r+1\) remain. Consequently any \(r\) erasures from the union still leave a forbidden prime for every \(\Delta\) in range. A simple cost floor: for any nonempty bank with product \(H\le Q+1\), \(\Delta=1-H\) is negative in range and has symbol \(+1\) at every bank prime. So a universal bank cannot have \(\log H\) smaller than order \(\log Q\).

## 3. Denominator consequence and scope

The [offset congruence and local-solubility transfer](https://github.com/eliottcassidy2000/math/commit/d4e2f0f676489f6bee1c6c226592b30b309ed645) assign each rational solution of \(abc=m^3,\ a^2+b^2+c^2=3m^2+1\) a negative integer \(\Delta=2u^2-s^2\) with \(|\Delta|\le s^2\ll(D/m)^2\), and \(\Delta\bmod p\) square or zero at every odd \(p\mid m\). Include the bank primes in \(m\), or omit any \(r\) of them, and infer \(|\Delta|>Q\) and \(D\gg m\sqrt Q\). For local integral solubility include all fixed primes below 101 and a growing power of 2 as in the transfer. For the unmarked five-root encoding choose its outlier parameter a multiple of four with \(M\gg m^2 Q^{1/4}\); the \(M^2/m^3\) term in the existing denominator minimum then does not reduce the new bound.

In particular take \(\eta_j=1/(8j)\) and choose \(Q_j\) growing so that the constructed \(m_j\) are strictly increasing and \(\log m_j\le Q_j^{1/(4j)}\). Use \(m_j\) equal to the bank product times the fixed small primes and \(2^{\lceil\log Q_j\rceil}\), so this is possible. Then \((\log m_j)^j\le Q_j^{1/4}\) while \(D/m_j\gg Q_j^{1/2}\) at every rational point. This is one sequence, not just a different bound for each fixed logarithmic exponent. No quantitative subpower rate with a varying implicit constant is asserted.

## Archive transfers and exact check

* [March's tournament Burnside exponent factorization](https://github.com/eliottcassidy2000/math/commit/472c8c3500e22d270cdd5326232406c0987f4a78) separates the cut and cycle contributions before summing. Here the same accounting choice means handling the universal block and its exceptional repair separately, not multiplying worst-case counts for every discriminant.
* [June's signed-LRC valuation visibility](https://github.com/eliottcassidy2000/math/commit/68d195214c3edd7c20af842f579d3743a5a5a9a7) distinguishes a visible prime from one killed by an extra factor. This gives the explicit reserve for square multipliers; the squarefree core alone does not certify an imprimitive discriminant at a prime dividing the multiplier.
* [November's tournament positional carry with a physical reader](https://github.com/eliottcassidy2000/math/blob/7ace65c422a514a925ece5c6e5041522c1f351d9/05-knowledge/results/chanpak_f1_physical_carry_20261114/JOINT_FIVE.md) uses separate menus for separate roles and checks the actual nonunit reader. Here the narrow test window and the true witness cutoffs serve separate roles; forcing both stages to use the same prime range forfeits the saving. The simultaneous Habiro readouts and joint-index Hodge discussion likewise suggested one common test and a check on every individual class, rather than a bound on the mean alone. Neither geometric theorem is needed in the proof.

Exact arithmetic spot check: at \(Q=40000,k=2\), the first bank has 21 elements and 24,310 squarefree cores. The computed \(A(d)\) agrees with \(\frac12((\sum_p(-d/p))^2-\sum_p(-d/p)^2)\) and the displayed elementary lower bound throughout. The sum of \(d A(d)\) over these cores is \(292911957\bmod 1000000007\). Scanning every negative integer in the same range finds 18 losses of a first-bank witness upon restoring a square factor, all at primes in the square multiplier. This checks the arithmetic reduction, not the analytic estimate.
