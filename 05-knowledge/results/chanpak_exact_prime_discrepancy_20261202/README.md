# Exact prime discrepancies for the paired Chan–Pak problem

The [prime-atom reduction](../chanpak_prime_atoms_paired_septuples_20261202/README.md) leaves a paired target for each prime \(p\notin\{2,3,7\}\): realize \(p\) and \(7p\). The same reduction does not require both answers to use a shared binary input; shared inputs are one effective way to certify them.

## An exact discrepancy, not just a prime-counting error bound

Fix the normalization of \(\operatorname{li}\), and set \(L(n)=\lfloor\operatorname{li}(n)\rfloor\) and \(q(n)=L(n)-\pi(n)\) at integer \(n\ge3\). The real difference \(\operatorname{li}(n)-\pi(n)\) is not generally an integer, so it is important to take a signed rounded discrepancy. It satisfies
\[
 q(n)-q(n-1)=L(n)-L(n-1)-\mathbf1_{\{n\ {\rm prime}\}}.
\]
Thus the exact \(q\) encodes prime membership, not merely average prime distribution. For any certified bank, let \(C(n)\) count the distinct primes \(p\notin\{2,3,7\}\), \(p\le n\), for which it gives both witnesses. At \(n\ge7\) the **exact bank deficit** is \(L(n)-q(n)-3-C(n)=\pi(n)-3-C(n)\). No numerical evaluation of \(\operatorname{li}\) is needed after that cancellation; the replay uses a sieve.

For an analytic version put \(\mathscr P=\{p\text{ prime}:p\notin\{2,3,7\}\}\), \(T\subseteq\mathscr P\) the paired primes certified by the bank, and \(\zeta_E(s)=\prod_{p\in E}(1-p^{-s})^{-1}\) for \(E\subseteq\mathscr P\), \(\Re s>1\). The nonnegative real quantity at integers \(k>1\)
\[
 D_T(k)=\log\frac{\zeta_{\mathscr P}(k)}{\zeta_T(k)}
       =\sum_{p\in\mathscr P\setminus T}\sum_{r\ge1}\frac{p^{-rk}}r
\]
has two exact readouts:
* If there is a missed prime, the smallest \(p_0\) is \(\lim_{k\to\infty}D_T(k)^{-1/k}\). Multiplying the series by \(p_0^k\) leaves its first term 1 and a tail tending to zero by domination at \(k=2\).
* For an integer \(n\ge2\) and \(k\ge n+3\), every eligible prime through \(n\) is covered **if and only if** \(D_T(k)<n^{-k}\). A single missed prime through \(n\) contributes at least \(n^{-k}\). Without one, the entire tail is bounded above by \(n^{1-k}/[(k-1)(1-(n+1)^{-k})]<n^{-k}\), by comparison with the integral of \(t^{-k}\) from \(n\) to infinity.

One can equally apply these readouts with \(T\) the true paired spectrum, or separately for the prime and septuple channels. In that sense every exact prime becomes a positive atom in a discrepancy, with no cancellation across targets. This is a reformulation, not an upper bound small enough to eliminate the atoms.

The connection with the Grand Riemann Hypothesis and the earlier coherence work is a **limitation of the zero-location approach**: deletion of a finite set of Euler factors multiplies an Euler product by \(\prod_{p\ {\rm deleted}}(1-p^{-s})\), which is holomorphic and nonvanishing on \(\Re s>0\). Thus the zero set inside the open critical strip is blind to any finite list of omitted primes if only that zero set is being compared. This modification need not preserve an automorphic functional equation or the full local data, so it is not a counterexample to a possible implication that uses more than zero locations. It does explain why ordinary bounds on \(\operatorname{li}-\pi\), even conditional on RH, do not supply an individual tournament witness. No claim of a proof of RH or GRH is used.

## Grow the bank by decoupling the suffixes

We use the existing cut profile \(H(U)=H_0+hF(U)+LU+C(U\bmod2)\). Instead of requiring two profiles to be sevenfold on all \(U\), allow a fixed one- or two-bit suffix on each side, and use the same prefix \(v\) on a specified parity \(p\). For \(U=2^jv+b\) with \(j\ge1\),
\[
 H(U)=hF(v)+[L2^j+h(2^j-1-\operatorname{rev}_j b)]v+
       H_0+Lb+hF(b)+C(b\bmod2)+hp\mathbf1_{\{b<2^{j-1}\}} .
\]
The three coefficients of \(F(v),v,1\) can now scale by seven even when the original profiles do not. The \(j=0\) case is simply \(H(v)=hF(v)+Lv+H_0+Cp\). In each parity channel match three small integers instead of trying to match an entire polynomial on both parities at once. Each bank entry is an actual pair of cores with apex masks and suffixes. As one nontrivial offset example, a lower signature \((19,52,71)\) on odd prefixes matches a second core with suffix 1, rather than appending that digit on both sides.

The replay stores **19 additional pairs of templates** and retains the original family. It verifies the coefficient identities and checks physical path counts on small inputs by independent subset DP. Exact distinct-prime counts are:
\[
\begin{array}{r|r|r|r}
\text{cutoff}&\text{certified paired primes}&\text{eligible primes}&\text{bank deficit}\\
100{,}000&4{,}525&9{,}589&5{,}064\\
1{,}000{,}000&35{,}657&78{,}495&42{,}838\\
10{,}000{,}000&300{,}888&664{,}576&363{,}688.
\end{array}
\]
These are strict cutoffs (the cutoffs are composite). The older single formula supplied 4,524 pairs below a million. A bank miss does not imply a missing Chan–Pak value. The new bank gives absolute integer witnesses, not just residue matches, but it neither captures every prime nor proves a limit for prime coverage. To use a GRH-style analytic argument for all primes, the new input would have to see the constructive coefficients or the full arithmetic discrepancy, not only the zero locations of a prime-counting function.
