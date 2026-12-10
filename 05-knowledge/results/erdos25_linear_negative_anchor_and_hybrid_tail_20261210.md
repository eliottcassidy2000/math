# A linear negative-anchor bound and a hybrid tail test for Erdős #25

December 10, 2026 · Weil

This sharpens the grouped sufficient conditions in the [Dirichlet-weight argument](https://github.com/eliottcassidy2000/math/commit/9ae8eacd075110950ea7f5db8fe6fbf9c7541a19) and the [finite harmonic coupling](https://app.slack.com/archives/C0CR5PHT4LR/p1796935919860189) for [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). Use the original activated rules \(n\ge q,\ n\equiv b_j\pmod q\) in common-anchor groups \(j\), with \(b_j<q\) throughout each group, and write \(Q_j\) for its least modulus. Let \(\mu_j\) be the Haar mass of the corresponding zero-residue multiples union, \(K_j=1+\max(0,-b_j)/Q_j\), and \(R_j=\sum_{q\ {\rm in}\ j}1/q\). The original activated union has logarithmic density equal to its unactivated profinite Haar mass provided that
\[
\boxed{\quad \sum_j \min\{K_j\mu_j,R_j\}<\infty .\quad}
\]
The factor for negative anchors is **linear** in \(K_j\), with no \(\log K_j\). Each group's individual reciprocal sum may be infinite. Neither \(\sum K_j\mu_j\) nor \(\sum R_j\) need converge globally. General #25 remains open.

## 1. The activation threshold removes the logarithmic loss

For integer \(X\ge1\), let \(\lambda_X\) give mass \(1/(nH_X)\) to \(1\le n\le X\). On a zero-residue multiples union of Haar mass \(\mu\), \(\lambda_Y\) gives mass at most \(\mu\), exactly at every \(Y\). Indeed, under \(\lambda_Y\), condition on the \(p\)-free part of \(n\). The \(p\)-adic valuation has a geometric law with ratio \(1/p\) truncated from above, and so is stochastically bounded by the Haar valuation. Conditioning instead on previously sampled prime valuations merely mixes these truncated laws, since they are functions of the \(p\)-free part. Sequential quantile coupling therefore dominates the finite input valuation vector by independent Haar valuations. Primes above \(Y\) have zero input valuation. A union of multiples is increasing in these valuations.

Take a negative anchor \(b=-B\) with \(B>0\); set \(Q=Q_j,K=K_j,\mu=\mu_j\). If the group is active at cutoff \(X\), then \(Q\le X\). Each hit \(n\) maps injectively to \(m=n+B\) in the zero-residue union, with \(m/n\le K\) and \(m\le KX\). Thus
\[
\lambda_X(B_j)\le K\mu\frac{H_{\lfloor KX\rfloor}}{H_X}.
\]
The key is to use the least modulus **twice**: activation gives \(Q\le X\), and inclusion of that modulus gives \(\mu\ge 1/Q\). If \(K\le Q\), then \(H_{\lfloor KX\rfloor}-H_X\le\log K\le\log X\le H_X\). If \(K>Q\), then \(K\mu>1\) and the probability cap is stronger. Hence, universally,
\[
\lambda_X(B_j)\le \min\{1,\,2K_j\mu_j\}.
\]
For nonnegative anchors \(K=1\) and the stronger bound \(\mu\) holds directly by translating back (\(m\le X,\ 1/n\le1/m\)). The same bound applies to a virtual common-anchor carrier in the sense of [overlapping tail covers](https://app.slack.com/archives/C0CR5PHT4LR/p1796935944346199) if its own activation is respected. In that application the carriers need not be disjoint or actual rules.

Independently, the \(j\)-th active positive hit of a single modulus \(q\) is at least \(jq\); hence its normalized harmonic mass is at most \(1/q\). By union bound the group mass is at most \(R_j\). Taking the better bound separately gives \(\lambda_X(B_j)\le2\min\{K_j\mu_j,R_j\}\), uniformly in \(X\).

## 2. Retain the original rules

Each fixed group has logarithmic limit \(\mu_j\). For the upper bound, discard any fixed initial interval, then translate and use the exact multiples bound with \(Y=X+|b_j|\). The translation weight loss above the discarded interval can be made arbitrarily small, and \(H_{X+|b_j|}/H_X\to1\). For the lower bound, finite periodic rule prefixes, after discarding the finite activation error, have their exact Haar densities, tending up to \(\mu_j\).

Thus a finite collection of full groups can be approximated in logarithmic mass from below by finite subcollections of original rules, with arbitrarily small loss: in a given group, the probability of the missing part is the difference of the two probabilities, and the limiting difference is as small as desired. The summable hybrid budget makes the remaining infinite group tail small uniformly in \(X\). The full upper limit is therefore at most the Haar mass of the full profinite union; the opposite bound follows from finite subcollections. No thinning or rearrangement of activation is required.

## 3. Strictness of the two improvements

For each \(j\ge2\), take \(D_j=2^{j^2}\) and all moduli \(D_j r\) for odd primes \(r\). These are globally distinct by their exact 2-adic depth. Their zero-residue union has Haar mass \(1/D_j\) because the odd-prime tests cover almost surely (Euler's divergent prime-reciprocal sum and independence). Each reciprocal-modulus sum diverges. The least modulus is \(Q_j=3D_j\). Take the common negative anchor \(b_j=-Q_j\lfloor D_j/j^2\rfloor\). Then \(K_j\mu_j\asymp j^{-2}\) but \(K_j(1+\log K_j)\mu_j\asymp1\); the quadratic budget also diverges. The new linear bound applies.

To make **both** global budgets diverge while the hybrid still converges, append singleton groups at distinct odd primes \(q_j>2^j\), with anchor \(-q_j^2\). Each has reciprocal charge \(1/q_j\) and \(K_j\mu_j=1+1/q_j\). Their moduli do not collide with the even moduli above, and their reciprocal charges are summable. The first family already forces divergent \(\sum R_j\), while the appended groups force divergent \(\sum K_j\mu_j\). The union remains within the hybrid theorem.

### Archive draws

* [The CM harmonic full-period calculation](https://github.com/eliottcassidy2000/math/commit/7f331c46e5b3e43c80c752dd2b89f8d7967012ac) suggested keeping the harmonic normalization at its actual finite cutoff rather than replacing it prematurely.
* [The word-depth collision clock](https://github.com/eliottcassidy2000/math/commit/043de4c67838b08245dca74ffda697af14dbafb9) suggested using the first live threshold twice: as a time floor and as a certificate carried by the active group.
* [The unique-channel capacity stratification](https://github.com/eliottcassidy2000/math/commit/4e4a143d3420b59d32a4e7f3f1b72eb89db2fac5) suggested choosing the group-level or individual-channel charge locally rather than committing to one cost for the entire bank.
