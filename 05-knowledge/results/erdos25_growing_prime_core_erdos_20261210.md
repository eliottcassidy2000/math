# Erdős #25: a slowly growing prime core

**Restricted theorem.** The [arbitrary-crossing finite-core theorem](erdos25_finite_core_log_gcd_localization_erdos_20261210.md) extends to moving prime cores. The moving CRT period must be priced in the integer count, and the low-load argument must be changed: conditional means on a moving core need not be monotone. The unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

Let \(A\) be the union of the activated single-residue rules \(a_i\bmod n_i\) with distinct \(n_i\) and activation \(x\ge n_i\). Let \(U\) be its unactivated profinite union. For every large \(X\) suppose a finite prime set \(S_X\) can be chosen so that:

1. \(k_X=|S_X|=o(\log X/(\log\log X)^2)\), and every prime dividing any \(n_i\) eventually belongs to \(S_X\).
2. For the rules with \(n_i\le X\), write \(n_i=d_{i,X}m_{i,X}\) by full \(S_X\)-part. Within these rules, the logarithmic outside gcd load in key order \((m_{i,X},n_i)\) is at most \(M\log m_{i,X}\) per rule with \(m_{i,X}>1\), for a fixed finite \(M\). Neither control on inactive rules nor eventual nesting of \(S_X\) is required.

Then \(A\) has natural density \(\mu(U)\). In (2), one may instead use the same condition only for the small full-modulus truncation below, together with an independently proved \(o(1)\) reciprocal bound for its late outside denominators.

## 1. Matching the two cutoffs

Put \(L=\log X\), \(k=|S_X|\), and set
\[
 \eta=\frac{1}{2+\log(k+2)},\quad
 B=A\log L/\eta,\quad D=e^B,\quad
 R=(k+1)B+\log L,\quad N=Xe^{-2R}.
\]
Choose the absolute constant \(A\) sufficiently large. Then \(R=o(L)\) by the assumed \(k=o(L/(\log L)^2)\). Keep only \(d_{i,X}\le D,\ n_i\le N\). To price the deletion of large smooth parts, use a Rankin exponent that moves with \(k\):
\[
 \log\prod_{p\in S_X}(1-p^{-(1-\eta)})^{-1}
 \ll \sum_{j=1}^k (j+1)^{-1+\eta}
 \ll \log(k+2).
\]
Indeed the \(j\)-th smallest prime in \(S_X\) is at least \(j+1\), the \(p^{-(1-\eta)}\) factors are uniformly bounded below one, and \((j+1)^\eta\le e\) on this range. By distinctness of \(n_i\), the total reciprocal weight deleted for large \(d_{i,X}\) is at most
\((1+L)e^{-\eta B}\prod_{p\in S_X}(1-p^{-(1-\eta)})^{-1}=o(1)\), since \(e^{-\eta B}=L^{-A}\) and \(k\le L\) eventually.

For the other deletions, \(m_{i,X}\in[Y,X]\) with \(Y=Xe^{-2R-B}=X^{1-o(1)}\). Each outside prime \(p\) occurs at most \(1+ML/\log p\) times in the deleted finite family, by charging its later appearances to its first occurrence in key order and using (2) of the hypotheses. Thus composite outside parts count at most \(O_M(\sqrt X L)\) by least prime divisor, and have summed reciprocal weight \(O_M(\sqrt X L/Y)=o(1)\). Prime outside parts have multiplicity \(O_M(1)\) on this range; the reciprocal prime sum is \(O((1+R+B)/(L-2R-B))=o(1)\) by the elementary upper bound for primes on dyadic blocks. All these reciprocal bounds also bound the normalized activated counts, since a rule contributes at most \(X/n_i\) hits.

The kept core parts divide \(Q_X=\prod_{p\in S_X}p^{\lfloor B/\log p\rfloor}\), with \(Q_X\le e^{kB}\). As in the fixed-core proof, counting any subset of kept rules on an arbitrary event modulo \(Q_X\) incurs total upper discrepancy at most \(NQ_X\), which is \(o(X)\). The modulus \(Q_X\) eventually contains the full lcm of any fixed finite prefix of rules: all its prime factors enter \(S_X\), and \(D\to\infty\). No equidistribution estimate in growing periods beyond the elementary \(O(Q_X)\) per rule is needed.

## 2. Low load without monotonicity

Condition on the full \(S_X\)-coordinates. Write \(\lambda_X(z)=\sum_{\text{kept }i}1_{B_{i,X}}(z)/m_{i,X}\) for the finite conditional hit mean, and let \(Y_X(z)\) denote the random number of kept Haar hits in that fiber. The same ordered gcd charging as before gives \(\operatorname{Var}(Y_X\mid z)\le C_M\lambda_X(z)\) with \(C_M=1+2M\). In particular,
\[
 \Pr(Y_X>0\mid z)\ge\frac{\lambda_X(z)}{\lambda_X(z)+C_M}.
\]
Use \(V_X=\{\lambda_X>H\}\). Haar mass of \(V_X\setminus U\) is at most \(C_M/H\) by the variance bound. For fixed finite prefix \(U_J\), the activated count on \(V_X\cup U_J\) is bounded by counting this whole periodic set: its normalized count is at most \(\mu(U)+C_M/H+o(1)\).

Outside \(V_X\cup U_J\), sum the kept individual counts, using the uniform counting bound for this event modulo \(Q_X\). On each core address \(z\) outside \(U_J\) the whole conditional fiber is outside \(U_J\), because its period already divides \(Q_X\). On those addresses with \(\lambda_X(z)\le H\), the last displayed inequality gives
\[
 \lambda_X(z) \le (H+C_M)\Pr(U\setminus U_J\mid z).
\]
The remaining normalized count is thus at most \((H+C_M)\mu(U\setminus U_J)+o(1)\), plus the \(o(1)\) discarded contribution. Send \(X\to\infty\) at fixed \(H,J\), then \(J\to\infty\), then \(H\to\infty\). The lower bound is finite-prefix periodicity. This proves the result without passing to a pointwise limit of \(\lambda_X\).

### Next gap

The allowed \(k=o(L/(\log L)^2)\) is a sufficient budget from \(kB\) (period) and the Rankin bound for the large smooth reciprocal tail; it is not a claimed phase transition. The load restriction concerns the entire active outside overlap graph, including pairs that never meet at any core address, since it also supplies a late-cofactor sparsity estimate. To get closer to the unrestricted problem, separate the two uses: price conditional compatible overlaps, then search for a substitute for late sparsity that charges late rules to actual integer carriers instead of discarding them individually.
