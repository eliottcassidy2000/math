# Canonical totient erasures stop at prime scale i, and record prefixes are convergents

2026-12-10. Combines the [reduced-denominator comparison](erdos50_reduced_denominator_deficit_20261208.md), the [tilted record law](erdos50_tilted_totient_marked_extreme_process_20261210.md), and Mertens-scale prime selection. This is an unconditional almost-sure result under each fixed prime-odds tilt. It does not supply a conditional cancellation bound at an exceptional rational center.

Use independent odds \(\theta/(p-1)\), \(\theta>0\), and enumerate selected primes \(p_i\). Let \(Q_i=\prod_{j\le i}p_j\), and \(q_i\) be the reduced denominator of \(r_i=\varphi(Q_i)/Q_i\). Call selected \(p_j\) erased at index \(i\) when \(j\le i\) and \(p_j\nmid q_i\). Equivalently, there is a selected \(p_k\le p_i\) with \(p_k\equiv1\bmod p_j\).

**The erasure frontier.** For every fixed \(\epsilon>0\), almost surely eventually at index \(i\):
* every selected prime \(\le i^{1-\epsilon}\) is erased;
* no selected prime \(> i^{1+\epsilon}\) is erased.

Thus the number of erased prime labels is \((\theta+o(1))\log\log i\) almost surely, and \(\log q_i/\log Q_i\to1\) with exponentially small relative error. The frontier is in the scale of the **index** \(i\), not the doubly exponential size of the current prime \(p_i\).

## Upper erase bound: use only one outgoing witness

The canonical clock gives \(\log\log p_i=(1/\theta+o(1))i\) almost surely. Fix \(c_+>1/\theta\), and take deterministic \(Y_i=\exp\exp(c_+ i)\). For any prime \(p\), the ordinary integer lattice gives
\[
 \sum_{\substack{p<r\le \exp(\sqrt p)\\r\equiv1\bmod p\\r\ {\rm prime}}}\frac1r
 \ll p^{-1/2}.
\]
For \(r\) beyond \(\exp(\sqrt p)\), [Bombieri–Vinogradov](https://doi.org/10.1112/S0025579300005313), applied as a bound on the one modulus \(p\), gives \(\vartheta(2u;p,1)\ll u/p\) on dyadic shells with \(u\ge\exp(\sqrt p)/2\). Indeed \(p\) is tiny relative to \(u\) and the error \(O_A(u/\log^A u)\) is \(O(u/p)\) there, for example with \(A=4\). Weighting each shell by \(1/(u\log u)\) gives total \(\ll (1+\log\log Y_i)/p\). By independence and the selection probability bound \(O_\theta(1/p)\), the probability of any selected cancellation edge from \(p>P\) into a selected prime \(\le Y_i\) is at most
\[
 O_\theta\!\left(P^{-1/2}+(1+\log\log Y_i)/P\right).
\]
At dyadic indices \(i=2^n\) take \(P=i^{1+\epsilon/2}\); the series is summable, so eventually there are no such edges. For an arbitrary intermediate index use the next dyadic index and the monotone property of erasure for a fixed prime. For large \(i\) this yields the cutoff \(i^{1+\epsilon}\).

## Lower erase bound: every small source finds some later target

Fix \(0<c_-<1/\theta\), and set \(X_i=\exp\exp(c_-i/2)\), \(Y'_i=\exp\exp(c_-i)\). Eventually this entire target interval is below \(p_i\), and well above every source \(p\le i^{1-\epsilon}\). Uniformly in such \(p\), the same theorem applied individually to \(p\), followed by partial summation, gives
\[
 \sum_{\substack{X_i<r\le Y'_i\\r\ {\rm prime},\ r\equiv1\bmod p}}\frac1r
 =(1+o(1))\frac{c_-i/2}{p-1}.
\]
One can integrate the \(O_A(u/\log^A u)\) error from \(X_i\); it is negligible compared to the displayed main term uniformly because the logarithm of \(X_i\) is exponential in \(i\). The chance that no such \(r\) is selected is at most \(\exp(-c_\theta i/p)\), so taking a union over all \(p\le i^{1-\epsilon}\) gives a summable bound. Thus all selected sources in that range are erased eventually.

The number of selected primes below \(i^{1-\epsilon}\) and below \(i^{1+\epsilon}\) is \((\theta+o(1))\log\log i\) in both cases, by inversion of the canonical clock. This traps the erase count. Also the erased log-product is \(O(i^{1+\epsilon}\log i)\) even if all integers up to the upper cutoff are used for the bound, and \(\log Q_i\ge\log p_i=\exp((1/\theta+o(1))i)\).

## Continued-fraction transfer at record scales

For \(x=e^{-S}\), \(|r_i-x|=x(e^{R_i}-1)\sim xR_i\). Define \(U_i=\log(1/R_i)/\log Q_i\) as in the canonical record law. Whenever \(U_i>2+\eta\) for fixed \(\eta>0\) and large index, the error is \(<1/(2q_i^2)\), so the reduced fraction \(r_i\) is a continued-fraction convergent by Legendre's criterion. If \(A_i\) is its next partial quotient, the standard convergent-error inequalities give
\[
 \frac{\log A_i}{\log q_i}
 = \frac{\log(1/R_i)}{\log q_i}-2+o(1)
 = (1+o(1))U_i-2+o(1).
\]
The point \(x\) is almost surely irrational because the law is atomless; the identity therefore has the usual infinite continued-fraction meaning. At the large canonical record scales \(U_i\asymp N^{1/\theta}\), the term \(-2\) is negligible and the denominator correction tends to one. Consequently the [marked Poisson record process](erdos50_tilted_totient_marked_extreme_process_20261210.md) also reads the normalized following partial quotients of these canonical convergents, with the same Fréchet tail constant and the same radical mark. This is a process on the canonical subsequence, not a classification of all continued-fraction records of a typical totient value.
