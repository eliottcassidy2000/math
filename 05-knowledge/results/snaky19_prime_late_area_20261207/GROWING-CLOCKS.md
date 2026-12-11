# When prime signs stop resembling independent bits but the overdue cost stays Brownian

Fix $q=18480N$. Draw the prime conductor $d$ uniformly from $X<d\le2X$, $d\equiv q/2-1\bmod q$. Let $Z=Z(X)\to\infty$ and $Z\le(\log X)^B$ for a fixed $B>0$. The earlier prime ensemble proof takes $X\to\infty$ at fixed $Z$ first. In this simultaneous limit the entire prime sign vector undergoes an information threshold, while its integrated positive deficit has the same limiting distribution on both sides. Incoming results on growing Pollock CRT moduli prompted the distinction between recovery of all labels and recovery of the observed statistic. [Fixed-band arithmetic product law](INFORMATION.md) · [Concurrent growing Pollock modulus calculation](../shannon_pollock_crt_overlap_growing_modulus_20261211.md)

Use the active primes and weights $w_p(t)$ from the fixed-band proof. Let $m$ be the number with $w_p(2Z)>0$, $U$ uniform law on their $2^m$ sign words, and $P$ their joint law when $d$ is drawn as above. For large $X$, the conductor exceeds every active prime. We have
$$
 m=\pi(2Z;q,1)+O(Z^{1/3})\sim \frac{2Z}{\varphi(q)\log Z}.
$$
Indeed all additional bases arise from odd powers of degree at least three.

## The full word has an entropy threshold

**PROVED with CITED Dirichlet GRH for the lower-scale assertion.** If $m\log2\le(1-\eta)\log X$ for a fixed $\eta>0$, then $\lVert P-U\rVert_{\rm TV}\to0$, and even $\chi^2(P\Vert U)\to0$. If $m\log2\ge(1+\eta)\log X$, then $\lVert P-U\rVert_{\rm TV}\to1$ unconditionally. In particular, at $Z\sim c\log X\log\log X$ the two open regimes meet at $c=\varphi(q)/(2\log2)$. The assertion at the critical constant itself requires finer estimates.

For the first assertion, the Walsh coefficient at a nonempty subset $S$ of the primes is the mean of $\prod_{p\in S}(p/d)$. Reciprocity represents it, up to a fixed sign, by a nonprincipal quadratic character of modulus $D_S=\prod_{p\in S}p$. Restricting to the fixed progression by orthogonality introduces characters modulo $q$ and none can cancel the primitive ramification at a prime of $D_S$. The uniform GRH prime-sum estimate and partial summation give
$$
 |\widehat P(S)|\ll_q X^{-1/2}\log X\ \log^2(2XqD_S).
$$
The extra logarithm safely allows for division by the number of sampled primes. Since $\log D_S\le\sum_{p\le2Z}\log p\ll Z$, the right side is $X^{-1/2}(\log X)^{O_B(1)}$. Walsh Parseval gives $\chi^2(P\Vert U)=\sum_{S\ne\varnothing}|\widehat P(S)|^2$. The bound follows on summing over fewer than $2^m$ subsets. For the converse, $P$ is supported on at most $\pi(2X;q,q/2-1)-\pi(X;q,q/2-1)$ words. Under $U$ this support has mass at most $O_q(X/(2^m\log X))$. This also gives the relative-entropy lower bound $m\log2-\log|\operatorname{supp} P|$. [Montgomery–Vaughan, conditional estimates, chapter 13](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/17.0_pp_419_451_Conditional_estimates.pdf) · [Verification of the Dirichlet GRH input](https://math.mit.edu/~drew/shortgrh/)

## The cost only tests low moments

**PROVED unconditionally using Siegel–Walfisz.** For *every* fixed $B$ as above let $B_q(t)=\sum_p w_p(t)$ and $V=Z\log Z/\varphi(q)$. Then
$$
 \frac{1}{Z\sqrt V}\int_Z^{2Z}(B_q(t)-\mu_d(t))_+\,dt
 \quad\Longrightarrow\quad \int_1^2 W(s)_+\,ds
$$
for standard Brownian motion $W$, with convergence of the first moment. Thus at $Z=(\log X)^2$ the prime sign law has total variation distance tending to one from independent bits, and the normalized cost still has the same Brownian law and leading mean as the independent ensemble.

To see this, for each fixed $k$ every nontrivial joint sign moment of at most $k$ *distinct* primes has size $O_{B,k,A,q}((\log X)^{-A})$ for every $A>0$. Its modulus is at most $q(2Z)^k$, so apply Siegel–Walfisz on those reduced classes in the conductor interval, using reciprocity and the exact cancellation of a nonprincipal character over units. The number of classes contributes only a fixed power of $\log X$, absorbed by increasing the input saving. Repeated signs cancel in pairs. Thus, compared to independent signs, each moment of order $k$ of a weighted sum $\sum a_p\varepsilon_p$ has error at most $O((\log X)^{-A})(\sum|a_p|)^k$.

For first-power receipts put $a_p=\log p/\sqrt V$ on $p\equiv1\bmod q$. Their variance clock up to $Zs$ tends to $s$, uniformly on $0\le s\le2$, by the fixed-progression prime number theorem. The largest jump tends to zero. A bounded linear combination of finitely many prefix sums has bounded $\ell^2$ coefficient norm and $\ell^1$ norm $O(\sqrt m)$. Every fixed moment therefore agrees asymptotically with its independent-sign counterpart. The elementary independent triangular-array Gaussian limit also holds in moments (expand the moments, keeping pairings and bounding repeated higher powers by the largest squared jump). The Gaussian distribution is determined by its moments, proving all finite-dimensional limits.

For tightness interpolate each jump across its interval of variance time. Over an increment of length $u$, the squared coefficient norm is at most $u$, and the fourth moment is at most $3u^2+O((\log X)^{-A}m^2u^2)$ by the same comparison. This uniform increment bound gives tightness. The total contribution from all higher powers divided by $\sqrt V$ is $O(Z^{1/3}\log(2Z)/\sqrt V)=o(1)$ in supremum norm. Integration of the positive part is continuous; bounded second moments of the normalized areas follow from the second-moment comparison and Cauchy–Schwarz. [Siegel–Walfisz and the prime number theorem in progressions](https://terrytao.wordpress.com/2009/09/24/the-prime-number-theorem-in-arithmetic-progressions-and-dueling-conspiracies/)

**PROVED with CITED input only for the fixed base progression.** The same limit and leading mean hold for the *original* area $D_d(Z)=\int(t/\varphi(q)-\mu_d(t))_+\,dt$ in this growing-conductor experiment. Indeed the normalized absolute discrepancy between the two area variables is bounded deterministically by
$$
 (Z\sqrt V)^{-1}\int_Z^{2Z}|t/\varphi(q)-B_q(t)|\,dt
      \ll_q (\log Z)^{-1/2}.
$$
For the full von Mangoldt progression sum this $O_q(Z^{3/2})$ integral bound follows from the fixed-clock local-square proof applied just to the characters modulo $q$. Discarding its even powers changes each prefix by $O(\sqrt t)$: squares cost at most $\sum_{p\le\sqrt t}\log p=O(\sqrt t)$ and higher powers cost $O(t^{1/3}\log(2t))$. The latter estimate sums weights over all powers of degree at least three per base. Thus the actual mean is asymptotic to
$$
 \frac{2(2^{3/2}-1)}{3\sqrt{2\pi\varphi(q)}}\,Z^{3/2}\sqrt{\log Z}.
$$
The extra square-root logarithm in the moving-conductor ensemble and the fixed-pair bound $O_{q,d}(Z^{3/2})$ describe different quantifiers. It is impossible to assign a single constant depending just on $q$ to the latter uniformly over all $d$. [Fixed-pair profile and its constants](SPECTRAL-AREA.md)
