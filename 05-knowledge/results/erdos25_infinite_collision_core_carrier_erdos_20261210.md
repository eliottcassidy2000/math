# Erdős #25: an infinite separating core and a harmonic carrier

**PROVED, restricted.** Revealing common initial prime digits makes a family of distinct anchor groups conditionally negatively associated, including when the revealed core has infinitely many primes. An arithmetic carrier can turn the resulting Haar saturation into logarithmic density without assigning an arithmetic density to any individual infinite-core fiber. The example below has a nontrivial logarithmic density although no fixed finite core meets the earlier summability-or-fullness criterion on every fiber. This does not settle [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

Let \(U\subseteq\mathbb N\) be the activated union of the rules; each rule has a finite activation clock, in particular the original clock \(q\) is allowed. Let \(A_e\subseteq\widehat{\mathbb Z}\) be the unactivated Haar event of the rules assigned to integer anchor \(e\), i.e. \(q\mid n-e\) at every rule in the group. Put \(A=\bigcup_e A_e\) and write \(\mu\) for normalized Haar probability. The logarithmic lower density of \(U\) is always at least \(\mu(A)\): every finite periodic subunion agrees with its activated analogue outside a finite set, and their measures increase to \(\mu(A)\).

## 1. Separate the anchors, not their entire moduli

For each prime \(p\) let \(D_e(p)\) be the supremum of \(v_p(q)\) over the rules at \(e\), with zero for an empty support. Reveal \(n\bmod p^{k_p}\), where
\[
k_p=\sup_{e\ne f}\min\big(v_p(e-f),D_e(p),D_f(p)\big).
\]
The supremum of the empty set is zero; at \(k_p=\infty\) reveal the entire \(p\)-adic coordinate. Denote the resulting sigma field by \(\mathcal C\). This is the smallest coordinatewise depth profile that rules out positive residual collisions by the depth test. Unlike a single modulus, it can have infinitely many nonzero entries. By product disintegration under Haar measure, conditional on the revealed digits, distinct prime-coordinate tails still have independent laws: each is Haar on its specified cylinder (or a point at infinite depth). This product kernel gives the conditional law first on finite cylinders, then on the whole product by the monotone class theorem.

At a prime with \(k=k_p<\infty\), discard locally impossible tests and treat levels already decided by \(n\bmod p^k\) as constants. An anchor has a random residual coordinate only if it agrees with the revealed residue and \(D_e(p)>k\). For these anchors the residual coordinate is \(v_p(n-e)-k\); take it to be zero at all other anchors. Two such coordinates cannot both be positive, because their centers would then agree modulo \(p^{k+1}\), contrary to the definition of \(k_p\). At a prime revealed in full there is no random residual coordinate. Given the core, each anchor indicator is an increasing function of its own residual coordinates across the primes.

For a vector with at most one positive coordinate, take increasing functions on disjoint coordinate subsets. Subtract their respective values at the zero vector. The two resulting nonnegative functions have product identically zero, hence their covariance is nonpositive. Independence preserves this property across prime vectors: condition on one vector, apply the inequality on the other independent vectors, then apply it to the conditional expectations, which are still increasing on disjoint coordinate subsets. Taking increasing functions of disjoint blocks preserves the inequality by substitution. This proves negative association for finite prefixes of the anchor indicators, conditional on \(\mathcal C\). Bounded convergence extends it to each finite list of full anchor indicators, since each of their finitely many input indicators is an increasing limit of finite unions. The proof also works if some extra digits beyond the specified core have been revealed coordinatewise.

Write \(\theta_e=\mu(A_e\mid\mathcal C)\). The same association inequality holds for decreasing functions by negating both functions. In particular, applying it repeatedly to miss indicators and then passing through finite lists gives
\[
\mu(A^c\mid\mathcal C)\ \le\ \prod_e(1-\theta_e).
\tag{1}
\]
For finitely many anchors it also gives the independent Bernoulli upper bound \(\prod_e(1-\theta_e+\theta_e e^{t w_e})\) for the conditional exponential moment of \(\sum_e w_e1_{A_e}\) at any real \(t\) and nonnegative weights \(w_e\); for \(t<0\) use decreasing factors. Thus this is an all-order statement, not just a nonpositive pair covariance estimate. It extends the local separation underlying the [shared-truncation kernel](erdos25_shared_truncation_kernel_erdos_20261210.md).

## 2. Compare with a carrier before taking the logarithmic limit

Suppose \(B\) is a core-measurable profinite event containing \(A\) up to a Haar-null set. Suppose also that there is an arithmetic carrier \(B_{\mathbb N}\) containing \(U\) up to a logarithmic-null set, whose logarithmic density equals \(\mu(B)\). For example the same union of divisibility tests may define both versions of \(B\). Then
\[
0\ \le\ \overline\delta_{\log}(U)-\underline\delta_{\log}(U)
\ \le\ \mu(B)-\mu(A)
\ \le\ \mathbb E_\mu\!\left[1_B\prod_e(1-\theta_e)\right].
\]
Consequently it suffices that, for almost every revealed core in \(B\), either \(\sum_e\theta_e=\infty\) or one of the footprints is 1. Outside \(B\) no saturation is required. This argument compares a lower bound from finite original prefixes with an upper bound on an actual arithmetic carrier. It does not exchange infinite-core conditioning with a harmonic limit.

Here is a useful supply of carriers. Given a fixed integer \(h\), take
\[
B_h=\bigcup_q\{n:\gcd(q,a_q-h)\mid n-h\}.
\]
This contains every original hit, even before activation. Each \(B_h\) has finite-periodic-prefix logarithmic approximation, by the [one-anchor harmonic comparison](erdos25_growing_anchor_clock_and_harmonic_domination_erdos_20261210.md). For clarity, for a union of multiples with center zero, draw independent geometric valuations at primes up to \(X\) and let \(N\) be their product of prime powers. Conditional on \(N\le X\), its law is proportional to \(1/n\) for \(1\le n\le X\). Discard from the union tests with primes bigger than \(X\); they cannot hit in this range. The remaining event is increasing in the valuations, whereas \(N\le X\) is decreasing, so their correlation is nonpositive (the independent-coordinate correlation inequality, proved by conditioning one coordinate at a time). The harmonic fraction is at most the Haar probability of the union. Finite prefixes give the reverse limiting bound. Translation by fixed \(h\) changes harmonic sums by a bounded amount, and the same holds for \(B_h\). Agreement of the full and finite-prefix densities gives convergence in logarithmic measure of their difference. Finite Boolean combinations therefore also have Haar-to-log agreement by approximating each input separately.

In particular \(U\) is contained in every finite intersection of the \(B_h\). If \(\mu(\bigcap_{h\in\mathbb Z}B_h)=\mu(A)\), then \(U\) has the expected logarithmic density even without core saturation: upper-bound its logarithmic limsup by successive finite intersections and use continuity of Haar measure from above. This does not presume that the infinite intersection itself has a logarithmic density. The comparison can be vacuous: with sparse prime moduli and alternating labels 0 and 1, all the \(B_h\) are full, even if \(\sum_q1/q<1/2\).

## 3. Strict infinite-core example with a nonsaturated part

Choose distinct primes \(p_j>2^{j+2}\) for \(j\ge1\). Let
\[
B=\bigcup_j\{n:p_j\mid n\},\qquad
\beta=1-\prod_j(1-1/p_j)\in(0,1).
\]
For every ordered pair \((j,m)\) of positive integers choose a distinct positive anchor \(e_{j,m}\) divisible by \(p_j\). For this group choose a fresh finite block \(R_{j,m}\) of private primes \(r>e_{j,m}\), excluding all carrier primes, with \(\sum_{r\in R_{j,m}}1/r\ge1\). These disjoint blocks exist by divergence of the prime reciprocal sum after deletion of the sparse \(p_j\)'s. At this anchor use the moduli \(q=p_jr\) for \(r\in R_{j,m}\). The original labels are canonical, since \(0<e_{j,m}<q\), every modulus is distinct, and the original clocks \(q\) work.

The separating core reveals exactly one digit at each \(p_j\) and nothing else: every group in its own \(j\)-column has depth one there and no private prime is shared. On a revealed point of \(B\), some \(p_j\) divides the point, and all the infinitely many \(m\)-groups in that column have \(\theta_{e_{j,m}}=1-\prod_{r\in R_{j,m}}(1-1/r)\ge1-e^{-1}\). Thus (1) gives full conditional coverage on \(B\), and there is no coverage off \(B\). The arithmetic carrier consists of multiples, so \(U\) has logarithmic density \(\beta\), and the complement asked for in Erdős #25 has density \(1-\beta\).

For **every** proposed finite core \(M\), look at the fiber \(n\equiv1\bmod M\). A carrier prime not dividing \(M\) survives. All but finitely many of the groups at that prime have private blocks avoiding \(M\), so their conditional Haar footprints are at least \((1-e^{-1})/p_j\), giving a divergent sum. Yet the Haar union on this fiber cannot be full: the carrier primes dividing \(M\) are disabled, and missing all remaining carrier primes has positive conditional measure \(\prod_{p_j\nmid M}(1-1/p_j)\). Therefore neither the summable-footprint case nor any full-fiber variance criterion applies on this fiber. The carrier argument handles exactly this combination of incomplete coverage and divergent footprints. There is no comparable carrier guaranteed for arbitrary residue labels.
