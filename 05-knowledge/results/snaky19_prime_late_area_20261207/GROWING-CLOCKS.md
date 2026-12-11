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

## One exceptional character and three ranges of averaging

**PROVED unconditionally.** The Brownian theorem for the centered cost holds throughout $\log Z=o(\sqrt{\log X})$. The one possible exceptional real character has too little influence on any fixed moment of this diffuse prime sum to affect the limit.

Fix a moment order $k$. The products $D_S$ of at most $k$ active primes satisfy $qD_S\le q(2Z)^k=\exp(o(\sqrt{\log X}))$. The classical uniform prime number theorem with one possible exceptional primitive character gives $|\widehat P(S)|\ll_q\exp(-c\sqrt{\log X})$ for all but at most one *nonempty* subset $S$ among these products (shrinking $c>0$ absorbs logarithms). Indeed the character expansion for a fixed progression uses the factors of conductor dividing $q$, disjoint from all active prime factors. The ramified part outside $q$ of the sole exceptional primitive conductor determines $S$ uniquely. An exceptional primitive character of conductor dividing $q$ contributes to no nonempty $S$. This follows equally by the progression form of the uniform theorem: summing over up to $q D_S=\exp(o(\sqrt{\log X}))$ classes absorbs this factor in the exponential saving. [Landau–Page theorem and the uniform PNT, §3](https://w3.impa.br/~goncalves/NotesDavenport.pdf)

For $Y=\sum a_p\varepsilon_p$ with bounded squared norm, the absolute coefficient of a specified nonempty sign monomial $S$ in $Y^k$ is
$$
 \left|\mathbb E_U[Y^k\prod_{p\in S}\varepsilon_p]\right|
 \ll_k \max_p|a_p|\,\Big(\sum_p a_p^2\Big)^{(k-1)/2}.
$$
Condition on all signs except one $p\in S$. The difference of the two $k$th powers is at most $2k|a_p|(|Y-a_p\varepsilon_p|+|a_p|)^{k-1}$. Independent Rademacher moments, or expansion and pairing at the next even order, give the stated bound. This one exceptional term hence vanishes in the finite-dimensional limits because the largest jump tends to zero. The sum of errors from the other monomials is at most $\exp(-c\sqrt{\log X})(\sum|a_p|)^k=o(1)$. For tightness on a variance interval of length $u$, the exceptional fourth coefficient is also bounded simply by $\mathbb E_U Y^4\le3u^2$; the ordinary errors total $o(u^2)$. This gives precisely the fourth-increment bound needed above. Under cited Dirichlet GRH the identical argument without an exceptional term works for all $\log Z=o(\log X)$, since every fixed-order product then has conductor $X^{o(1)}$ and the bias per nontrivial monomial is $X^{-1/2+o(1)}$.

**PROVED unconditionally for the centered part on polynomial bands.** Fix $\delta>0$ and $C<\infty$. If $X^\delta\le Z\le CX$, then
$$
 \mathbb E_d\int_Z^{2Z}|B_q(t)-\mu_d(t)|\,dt
 \ll_{\delta,C,q,\epsilon} Z^{3/2+\epsilon}.
$$
For first powers the quadratic large sieve, extended to all odd squarefree conductors $d\le 2X$ by positivity, bounds the sum over $d$ of the squared prefix by
$$
 \ll_\eta (XZ)^\eta(X+Z)
              \sum_{\substack{p\le t\\p\equiv1(q)}}(\log p)^2.
$$
The estimate here uses $(p/d)$ directly. Divide by the $\asymp_q X/\log X$ sampled conductors, use the fixed-modulus prime number theorem, Cauchy–Schwarz, and integrate over a band of length $Z$. Absorb logarithms and $(XZ)^\eta$ by choosing $\eta$ small compared with $\delta\epsilon$. Higher powers cost $O(Z^{1/3}\log(2Z))$ per prefix as before. When $d\le2Z$ the possible ramified even powers add at most $O(\log(2Z))$ per prefix, harmless in this estimate; the first-power character is already zero at $p=d$. By Markov's inequality, using the mean estimate with a smaller epsilon, the corresponding bound with any fixed $\epsilon>0$ holds for all but an $O(Z^{-\epsilon/2})$ fraction of these prime conductors. Adding the deterministic base-clock debt gives the same statement for the actual excess over that debt. [Heath-Brown, *A mean value estimate for real character sums*](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/72/3/108575/a-mean-value-estimate-for-real-character-sums)

This last theorem asks for a cost bound and does not assert the Brownian law on a polynomial band. The diffuse one-character argument above proves the law on the indicated smaller range.

## How large must the fixed-clock constant be?

**PROVED with CITED Dirichlet GRH.** Fix $0<\alpha<1/4$ and $Z=X^\alpha$. A positive proportion of the admissible prime conductors in *each* sufficiently large interval $(X,2X]$ satisfy
$$
 D_d(Z)\ \ge\ c_{q,\alpha}\,Z^{3/2}\sqrt{\log d}.
$$
Consequently the best constant $\sup_{Y\ge2}D_d(Y)/Y^{3/2}$ in the fixed-clock theorem grows at least this fast along a positive proportion of conductors. This is a power-scale conclusion even though the preceding Brownian convergence proof requires a subpower scale under GRH.

For each cut $t\in[Z,2Z]$ use first powers and write $S(t)$ for the signed sum divided by $\sqrt{V}$, $V=Z\log Z/\varphi(q)$. Its independent-sign variance is bounded above and below by positive constants uniformly there, its mean is zero and its fourth moment is bounded. At moment orders at most four all nonempty sign products have bias $O_q(X^{-1/2}\log^3 X)$ by the character estimate above, since all their conductors are at most $q(2Z)^4$. The normalized coefficients have $\ell^1$ norm $O_q(\sqrt{Z/\log Z})$ by the prime number theorem. Thus all moment errors are $o(1)$ uniformly in $t$, using $2\alpha<1/2$ at order four. In particular $\mathbb E S=o(1)$, $\mathbb E S^2\gg1$, $\mathbb E S^4\ll1$. Interpolation yields $\mathbb E|S|\ge(\mathbb E S^2)^{3/2}/(\mathbb E S^4)^{1/2}\gg1$, so $\mathbb E S_+\gg1$. Integrating and applying Cauchy–Schwarz gives a mean $\gg Z\sqrt V$ and a second moment $O(Z^2 V)$ for the first-power centered area. Higher powers are uniformly negligible on this scale. Paley–Zygmund gives a positive fraction above a fixed positive multiple of $Z\sqrt V$. The deterministic integrated base-clock error is $O_q(Z^{3/2})$, and $\log Z=\alpha\log X$. This yields the stated bound for the actual overdue area.

## All cuts on a polynomial band, including a cut chosen after observing the receipts

**PROVED unconditionally for the centered path.** With the same conductor sample and $X^\delta\le Z\le CX$, for every $\epsilon>0$,
$$
  \mathbb E_d\sup_{0\le t\le2Z}|B_q(t)-\mu_d(t)|^2
     \ll_{\delta,C,q,\epsilon} Z^{1+\epsilon}.
$$
Order the first-power primes up to $2Z$ and pad the list with zeros to a power of two. Each prefix is a union of at most one binary interval at each of $O(\log(2Z))$ scales. Cauchy–Schwarz bounds its squared sum by that many times the sum of the squares of the chosen interval sums. To take the supremum, allow all intervals at every scale on the right. Apply the same quadratic large sieve to each interval (by zeroing coefficients outside it). At one scale the coefficient supports are disjoint, so their squared weights still sum to $\sum_{p\le2Z}(\log p)^2$. The scales cost a second logarithm. Normalizing by the number of conductors, absorbing logarithms as in the polynomial-band estimate, and restoring the uniformly bounded higher-power remainder proves the assertion. [Heath-Brown's quadratic large sieve](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/72/3/108575/a-mean-value-estimate-for-real-character-sums)

Thus any observation time chosen from the entire receipt history, even with additional labels, has mean centered absolute discrepancy $O(Z^{1/2+\epsilon})$. The same path bound covers every subinterval at once, with a factor two for its two endpoints. A band cost formed by an adaptive density on time of total mass at most $Z$ has centered mean at most $O(Z^{3/2+\epsilon})$, regardless of the dependence of that density on the conductor. This argument averages the conductors, and the centered quantity uses the deterministic base-clock receipts $B_q$.
