# The sharp smooth-conductor pruning exponent also holds for activated unions

2026-12-10. [Erdős's smooth-conductor pruning](erdos25_quenched_smooth_conductor_pruning_erdos_20261210.md) bounds the erased union by a reciprocal modulus sum, and [Parmenides's Slack follow-up](https://app.slack.com/archives/C0CR5PHT4LR/p1796894689197669) identified the candidate reciprocal exponent. Here a log-wide prime band establishes the lower bound, and independent label choices show that overlaps cannot improve the uniform first-order pruning exponent, even for the actual activated union.

Fix \(A,c>0\), put \(L=\log\log X,\ z=(\log X)^A\), and call a singleton rule bad if its clipped conductor \(d\), as defined in the pruning note, exceeds \(\exp(cL^2/\log L)\). Over finite families of singleton rules with distinct moduli \(m\le X\), the worst bad-rule union mass is
\[
 \exp\bigl((\min(0,1-c/A)+o(1))L\bigr).
\]
This holds for the undelayed Haar model, the harmonic count with each rule activated at \(m\), and the similarly activated ordinary count, as three assertions about their respective suprema. In particular when \(c>A\), overlap alone cannot improve the exponent uniformly over singleton labels. This does not obstruct a better estimate under additional global restrictions on the rules.

## A log-wide tail of smooth divisors

The upper bound is the prior Rankin ledger, capped at one: choose \(\sigma=\log L/(AL)\), so the z-smooth reciprocal tail is at most \(\exp(-(c/A+o(1))L)\) and the cofactor harmonic sum at most \(\exp(L+o(L))\). The activated ordinary and normalized harmonic contribution of an individual rule is at most \(1/m\).

For the matching ledger lower bound set \(\eta=1/\log L\) and use primes in \([z^{1-\eta},z]\). Their summed reciprocal \(W\) is \(\asymp\eta\) by Mertens' estimate with an \(O(1/\log z)\) error (or partial summation from [Dusart's Chebyshev bound](https://arxiv.org/abs/1002.0442)). Select
\[
 k=\left\lfloor \frac{cL^2}{(1-\eta)\log z\,\log L}\right\rfloor+1
    =(c/A+o(1))L/\log L
\]
distinct primes from this band and multiply them into \(d\). Each \(d\) is above cutoff but is \(X^{o(1)}\). If one samples \(k\) primes independently with weights proportional to \(1/p\), the collision probability is at most \(\binom k2/(W z^{1-\eta})=o(1)\). Thus the sum of \(1/d\) over these distinct products is \((1-o(1))W^k/k!=\exp(-(c/A+o(1))L)\).

The band width matters: the reciprocal mass of \([z/2,z]\) is only \(\asymp1/L\), leading by itself to exponent \(-2c/A\) after the factorial. Using a log-wide band still gives \(\log p=(A+o(1))L\), but avoids paying this extra factor.

Fix a small \(\alpha>0\). Multiply each \(d\) by any \(z\)-rough cofactor \(s\le X^{\alpha/2}\), to obtain distinct moduli \(m=ds\le X^\alpha\); unique factorization recovers \(d\). The rough cofactor reciprocal sum is \(\exp(L-o(L))\). One elementary lower proof restricts to primes \(z<p\le X^\beta\) for an absolute fixed \(\beta>0\) sufficiently small in terms of \(\alpha\). Their reciprocal Euler product is \(\exp(L-o(L))\) by Mertens. Under the normalized geometric weights for that product the expected \(\log s\) is \(O(\beta\log X)\) by the prime counting upper bound; Markov leaves a fixed fraction below \(X^{\alpha/2}\). It follows that \(S=\sum_m1/m=\exp((1-c/A+o(1))L)\) over this family.

## Turn the ledger into genuine union mass

Independently for each \(m=ds\), choose a uniform label among residues modulo \(m\) invertible modulo \(d\); it need not be a unit modulo \(s\). The rule's clipped conductor really is \(d\): its modulus contains exactly the chosen \(z\)-smooth squarefree part, and none of those primes divides its label. For a value \(n\) coprime to all primes at most \(z\), each congruence hits with probability \(d/(m\varphi(d))\ge1/m\). Whenever \(n\) is in the active range \(n\ge X^\alpha\), *all* are eligible. Conditional on this \(n\) the label choices are independent, so the expected indicator of the bad union is at least
\[
                   1-e^{-S}\gg\min(1,S).
\]

The available mass of such rough test values is \(\exp(-o(L))\) in each model:

* **Haar:** it is \(\prod_{p\le z}(1-1/p)\asymp1/\log z\); activation is not imposed in this model.
* **Harmonic:** take \(n=sp\), where \(s\le X^{\alpha/2}\) is any rough cofactor and \(p\in[X^{2\alpha},X^{3\alpha}]\) is prime. For \(\alpha<1/5\) the products are active and at most \(X\), and \(p\) is uniquely the largest factor. The prime band has reciprocal mass tending to \(\log(3/2)>0\), so the normalized rough test mass is at least \(\exp(L-o(L))/H_X=\exp(-o(L))\).
* **Ordinary:** for each of the same \(s\), take primes \(p\in[X/(2s),X/s]\). Uniformly these have cardinality \(\gg X/(s\log X)\) by the PNT, and the products lie in \([X/2,X]\) with a unique largest prime \(p>X^{1/2}\) for large \(X\). Sum over \(s\) and divide by \(X\).

Integrating the expected hit indicator over each model proves the lower bounds and hence the existence of a deterministic label assignment achieving each claimed supremum exponent. The argument concerns the finite-cutoff worst case and does not assert that one infinite labeled system realizes all these maxima or settle the unrestricted Erdős #25 density question.
