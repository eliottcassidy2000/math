# Erdős #25: price only the low-density fibers

**Proved transfer criterion.** A periodic partition splits the proof into fibers already almost full in Haar probability and fibers where the fractional divisor-cover cost is small. Only the low fibers need a cover. The method gives a new proof of the known bounded-compatible-GCD-width case without rank descent, improves the small-width counting bound from \(B^2\delta/(1-\delta)\) to \(B\delta/(1-\delta)\), and gives a conditional error test for unbounded width. The unrestricted [Erdős problem](https://conjectures.io/problems/erdos25-erdos-25) remains open.

Write \(A_i=[a_i]_{m_i}\) for the unactivated cylinders in \(\widehat{\mathbb Z}\) with Haar probability \(\mu\). In the positive integers rule \(i\) applies only after a finite \(T_i\ge m_i\). Repeated moduli, arbitrary residues and arbitrary finite delays are allowed. Let \(U=\bigcup_i A_i\) and \(E\) be the activated union.

## 1. A finite partition estimate with the original activation

For \(F=[r]_Q\), retain compatible rows and write \(n=r+Qt\), \(0\le r<Q\). The quotient rows are single cylinders \(A'_i\) of modulus \(m'_i=m_i/\gcd(m_i,Q)\). Haar probability on this \(t\)-chart is conditional probability on \(F\). Let \(\delta_F=\mu(U\mid F)\).

A fractional cover in the \(t\)-chart assigns weights \(w_G\ge0\) to residue gates \(G=[b]_e\), covering each row by total weight at least one over its eligible gates, with eligibility requiring \(A'_i\subset G\), \(e\mid m'_i\). Let \(c_F\) be the infimum of \(\sum_G w_G/e\) (including the always-eligible modulus-one gate is permitted).

If an actual integer hit uses row \(i\), all its eligible gates have \(e\mid m_i\), so they are legal with threshold \(n\ge e\), **not** \(n\ge Qe\). A fixed gate in the original integers is one residue class modulo \(Qe\) with this threshold. Its normalized count tends to \(1/(Qe)\). Uniformly in \(X\), the normalized count is zero for \(X<e\), and otherwise at most \(1/(Qe)+1/X\le2/e\). Dominated convergence for the summable cover weights therefore gives
\[
  \overline d(E\cap F)\le \frac{1}{Q}\min(1,c_F).
\]
The factor \(1/Q\) is an **asymptotic** count; using it as a finite bound would lose early legal hits.

A finite prefix of the original bank has natural density equal to its Haar union mass, since the delays change only finitely many integers. Thus \(\underline d(E)\ge\mu(U)\). Read the cover only in low fibers, for example
\[
  \overline d(E)\ \le\
    \mu\{f_Q>1/2\}+\frac1Q\sum_{\delta_F\le1/2}\min(1,c_F),
    \qquad f_Q=\mathbb E[1_U\mid n\bmod Q].
\]
Along any nested sequence cofinal for divisibility, \(f_Q\to 1_U\) in \(L^1\) (approximate \(U\) by a finite union of its original cylinders, which is measurable for all sufficiently large such \(Q\)). Hence the first term tends to \(\mu(U)\). If the summed low-fiber cover term tends to zero, the natural density equals \(\mu(U)\). The same conclusion holds for finite-prefix approximation in upper natural density because \(\mu(\bigcup_{i\le j}A_i)\uparrow\mu(U)\).

## 2. The matrix test inside a low fiber

The following calculation is for any bank of quotient rows; omit the primes on their notation. Give row \(i\) a list \(T_i\) of eligible labeled divisor gates, including its own cylinder, with \(|T_i|\le B\). A compatible distinct pair \(i,j\) is *tracked* if its exact common gate of modulus \(g_{ij}=\gcd(m_i,m_j)>1\) is on both lists. Incompatible pairs and coprime pairs need not be tracked. Let \(S\) bound the ordered sum
\[
 \sum_{\substack{i\ne j\ \mathrm{compatible,\ untracked}\\g_{ij}>1}}
          \frac{g_{ij}-1}{m_i m_j}.
\]
The same argument allows the smaller supremum of this expression with \(1/(m_i m_j)\) replaced by \(z_i z_j\), over finitely supported nonnegative \(z\) satisfying the gate capacities below. An infinite value simply gives no estimate.

For a finite bank, LP duality identifies the cheapest listed fractional cover with the largest \(Z=\sum_i z_i\) subject to \(z_i\ge0\) and
\[
   \sum_{i:G\in T_i} z_i\le 1/e \quad(G\text{ of modulus }e).
\]
In particular \(z_i\le 1/m_i\). The matrix \(K_{ij}=g_{ij}1_{\{i,j\ {\rm compatible}\}}-1\) is the covariance matrix of the \(m_i1_{A_i}\)'s. Set \(W=\sum_i m_i z_i1_{A_i}\). Include the diagonal in the own-gate charge. A tracked positive covariance is at most \(g_{ij}z_i z_j\), charged to its one common gate. Each gate's contribution is then at most \(e(\sum_{i:G\in T_i} z_i)^2\le\sum_{i:G\in T_i}z_i\). Summing gives
\[
  \operatorname{Var}W=z^\top K z\le BZ+S.
\]
The incompatible entries have the correct negative sign, and coprime entries are zero. From \(W=0\) off the Haar union and Cauchy–Schwarz, if its width is at most \(\delta<1\) then \((1-\delta)Z^2\le\delta(BZ+S)\). Consequently
\[
 c\ \le\ B\frac{\delta}{1-\delta}+
          \sqrt{\frac{\delta S}{1-\delta}}.
\]
This also applies to a countable bank: finite LP bounds remain valid when one discards rows and retains their lists; clip primal weights to \([0,1]\), take a diagonal subsequence, and use the finite list of each row and Fatou. This is the listed fractional argument from [bounded compatible gcd branching](https://github.com/eliottcassidy2000/math/commit/fe48aa18cdfe8d568bffbe0ce1b2e3a8671d8d1a) with no rounding to integral cover, and with a separate covariance estimate for untracked pairs. It also uses the related [localized fractional transfer](https://github.com/eliottcassidy2000/math/commit/c3000260ab8d601e75fca58c8ea3376cf3460563) but needs no previously certified base bank.

## 3. Conditional unbounded-width criterion and benchmarks

In each low fiber choose its own lists and its own bounds \(B_F,S_F\). A sufficient condition for the claimed density is
\[
 \frac1Q\sum_{\delta_F\le1/2}
    \min\!\left\{1,\ 2 B_F\delta_F+\sqrt{2\delta_F S_F}\right\}\ \longrightarrow 0
\]
along the cofinal nested sequence. Empty fibers contribute zero. Ill-controlled fibers can be paid at their whole relative measure, and there is **no** requirement on the overlap width or pair sum in high fibers. This is a conditional criterion, not an automatic bound for a general family; it is distinct from the [uniform subquadratic-untracked-overlap hypothesis](https://github.com/eliottcassidy2000/math/commit/e826117563eb9f62c90e25c4bbecd6144f091c6b).

For the bounded-width corollary, use the own gate and every distinct realized compatible gcd gate. On passing to a fiber, two compatible quotient rows were compatible originally, and their quotient gcd is \(g_{ij}/\gcd(g_{ij},Q)\), so the number of distinct choices per row cannot increase. Hence \(B_F\le B\), \(S_F=0\) in every low fiber. The low Haar integral \(Q^{-1}\sum_{\delta_F\le1/2}\delta_F\to0\) by \(L^1\) approximation. This recovers [Lagrange's bounded-actual-overlap theorem](https://github.com/eliottcassidy2000/math/commit/6fa8a10f7f0b072b6f38bd60ef435f82f99971c0) and the [older bounded-rank class](https://erdosproblems.ai/wiki/research/erdos_25/bounded_prime_rank), not a novel assertion of either special case. At \(Q=1\), every eligible gate counts at most \(X/e\) after activation at \(e\), so the linear bound in \(B\) also holds at every finite \(X\).

For a simple check that one need not control any overlap on a saturated fiber, add every zero class modulo \(2d\), \(d\ge2\), to a bank of odd-only rows modulo \(2p\), with the \(p\)'s distinct odd primes and one arbitrary phase consistent with oddness. The new even-side family has unbounded compatible gcd branching and no finite union covers the whole even fiber in Haar: there are finitely many prime divisors of its retained \(d\)'s and a positive mass avoiding all of them. The even fiber nevertheless has conditional Haar width 1. It drops out of the test at \(2\mid Q\); the odd fibers have uniformly bounded quotient overlap width. This fixture deliberately tests skipping a highly overlapping side, not a claim that this simple split was previously unprovable.

The next proof obligation is to estimate the low-fiber quadratic form from witness information when no uniform list bound is available. In particular, pair counts should be discounted by actual remaining Haar width before paying for high-rank witnesses. A bound independent of all width/energy is not justified by this method; the [rank-free divisor-cover obstruction](https://github.com/eliottcassidy2000/math/commit/6c3d7e231cfb20ccf0575730161ffab8a22484dc) gives a direct warning.

## Archive lenses

- March's [compatible succession census](https://github.com/eliottcassidy2000/math/commit/fcb6bcbf7cf76adb52730d31ecbf95b2e7a1e65a) identifies realized overlap only after the relative permutation is fixed. Here the actual residue compatibility decides the sign of the covariance entry.
- June's [Burnside GCD/phi kernel](https://github.com/eliottcassidy2000/math/commit/fe2d5a1e10e1477c42a925c27dc4434698038f2b) writes an apparent pair interaction as a quadratic form in divisor coordinates. Here the phase-marked exact-gcd gates retain the compatibility that a bare GCD matrix would lose.
- September's [independent Collatz excursion audit](https://github.com/eliottcassidy2000/math/commit/d5d800b29d602403c50f1e3076fd97630dab7961) separated controlled and uncontrolled profiles before a limit argument. Here the concrete split is the Haar conditional threshold \(1/2\): only low fibers enter the energy bill.
