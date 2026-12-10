# Erdős #25: any excess has a subfamily of arbitrarily small Haar footprint

**Proved, reduction.** Suppose a distinct-modulus single-residue system has positive upper logarithmic excess over its finite-prefix Haar limit. For every \(\epsilon>0\) and \(N\), some subfamily using only original moduli \(q>N\), with unchanged residues and clocks, still has positive excess and has Haar footprint less than \(\epsilon\). One can localize it to one fixed \(\gcd(q,M)\) stratum and one residue modulo that gcd. Together with the [excess-to-oscillation reduction](erdos25_excess_heredity_and_thinning_erdos_20261210.md), this restricts the universal question to systems of arbitrarily small Haar footprint. It does not give a positive lower bound on the new excess independent of \(\epsilon\).

## 1. The excess is a measure on the closed boundary

Write \(C_q\) for the unactivated residue cylinder, \(D_q=\{n\ge q:n\equiv a_q\bmod q\}\), \(A=\bigcup C_q\), and \(D=\bigcup D_q\). The full harmonic sampling laws \(H_X^{-1}\sum_{n\le X}n^{-1}\delta_n\) converge weakly to Haar \(\mu\) on \(\widehat{\mathbb Z}\), by periodic equidistribution and uniform approximation by locally constant functions. Select an increasing sequence \(X_j\) on which the normalized reading of \(D\) tends to its upper limit \(L\), and pass to a subsequence on which the hit subprobabilities converge weakly to \(\nu\). This is possible on the compact metrizable profinite group. Then \(0\le\nu\le\mu\). Every fixed finite cylinder union \(A_K=\bigcup_{q\le K}C_q\) is clopen and agrees with its activated version on all sufficiently large integers. Therefore \(\nu(A_K)=\mu(A_K)\), and domination gives \(\nu|_A=\mu|_A\). Since all actual hits lie in \(A\), \(\nu\) is carried by \(\overline A\). Consequently
\[
 \nu=\mu|_A+\lambda,\qquad 0\le\lambda\le\mu|_{\partial A},
 \qquad \lambda(\widehat{\mathbb Z})=L-\mu(A).
\]
In particular, positive excess is arithmetic weight supported on the closed boundary, not just a discrepancy in the sum of full cylinders. The same description holds for every subsequential limit and for a localized clopen reading.

## 2. Find a thin cylinder that still sees excess

Partition by moduli \(M_j=j!\), or any cofinal divisibility chain. By conditional expectation convergence, the relative fraction
\[
 \theta(P)=\mu(A\cap P)/\mu(P)
\]
of the cell \(P\) containing \(x\) tends to 0 for Haar-almost every \(x\notin A\). This also holds for \(\lambda\)-almost every \(x\) by domination. Hence for any \(\epsilon>0\) there is a finite cylinder \(P=\{x:x\equiv b\bmod M\}\) with \(\theta(P)<\epsilon\) and \(\lambda(P)>0\); indeed, summing \(\lambda\) over the cells with \(\theta<\epsilon\) approaches the full excess.

Discard rules incompatible with \(P\), and group the remaining rules by \(g=\gcd(q,M)\). Denote the activated and Haar unions in each group by \(D_g,A_g\). For every finite cutoff \(K\), if a point of \(P\) lies in \(D\) but not in the activated prefix through \(K\), it lies in \(D_g\) outside that group's own activated prefix for at least one \(g\). Thus
\[
 \lambda(P)\le \sum_{g\mid M}
 \left(\limsup_X h_X(P\cap D_g)-\mu(P\cap A_g)\right).
\]
To see the limit carefully, first use the set inclusion at fixed \(K\). Subtract the convergent group-prefix readings on the right, and take the left-hand limit along \(X_j\) from section 1. Then let \(K\to\infty\); there are only finitely many groups. The same inequality holds if one groups only rules with \(q>N\): include \(N\) among the rules already invisible to the new-exposure test, by taking \(K\ge N\) on the left. Every group term on the right is nonnegative by finite-prefix approximation. At least one is at least \(\lambda(P)/\tau(M)>0\).

For that group its **global** excess is at least its local excess. Outside \(P\), the lower harmonic reading is at least \(\mu(A_g\setminus P)\) by finite-prefix approximation; use a subsequence approaching the local upper limit inside \(P\). This step is essential: local failure is not presumed to survive a signed cancellation against some other progression.

## 3. The gcd stratum pays only its conditional Haar cost

On the slice \(x\equiv b\bmod g\), write \(x=b_0+gy\) using \(b_0\in[0,g)\). The group's rules have reduced moduli \(q/g\). All are individually coprime to \(M/g\), and all are confined to that slice. The condition \(x\in P\) becomes a single residue condition on \(y\bmod M/g\), independent under Haar of any finite reduced union. Continuity from below gives the same for the whole group. Thus
\[
 \mu(A_g)=\frac{M}{g}\mu(P\cap A_g)
 \le\frac{\theta(P)}g<\epsilon.
\]
This proves the claim with **unchanged** rules. There is also an optional exact renormalization to the \(y\)-coordinate. Distinct \(q\)'s in the stratum stay distinct, and for integer \(y\) the clock \(b_0+gy\ge q\) is exactly \(y\ge q/g\). The constant \(b_0<g\) perturbs normalized harmonic sums by \(o(1)\), so the renormalized total Haar and global excess are multiplied by \(g\); the Haar footprint is still at most \(\theta(P)\). In this reduced system every modulus is coprime to \(M/g\).

It would not suffice to divide the modulus and change coordinates by the whole \(M\): that can move the activation threshold by a factor and can merge rules from different gcd strata. No such alteration is needed here.

## Consequences and remaining gap

For each fixed \(\epsilon>0\), proving the logarithmic-density assertion for all systems with Haar footprint below \(\epsilon\) would settle [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). A hypothetical witness provides an actual oscillating subfamily in that range, including after imposing a prescribed finite lower cutoff on the moduli. The monotone group decomposition can also be iterated to get nested excess subfamilies whose Haar footprints tend to zero. The excess may also tend to zero: the bound above loses a divisor-count factor and the cylinder can have very small mass. This does not produce a zero-Haar example or a proof of the conjecture.
