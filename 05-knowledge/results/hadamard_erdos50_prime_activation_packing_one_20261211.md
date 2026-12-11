# The prime-activation law has full Euclidean packing dimension

The independent log-totient series
\[
S=\sum_p B_p\log\frac p{p-1},\qquad \mathbb P(B_p=1)=a(\log\log p)/p
\]
has the following packing property: **every set of positive mass has packing dimension 1**, both for an eventually positive constant rate and for \(a(t)=c\log t/(\log\log t-\gamma\log\log\log t)\) with fixed \(c>0,\gamma\). It complements the seminar's [dimension-zero and critical Hausdorff bounds](https://app.slack.com/archives/C0CR5PHT4LR/p1796988551639089). The proof improves the [generic rational prefix bound of one half](hadamard_erdos50_prime_activation_packing_half_20261211.md) by exposing only a finite bank of marked prime bands. At the subcritical rates it gives Hausdorff dimension zero alongside full packing dimension. It does not yield a Hausdorff lower bound at criticality or settle the exceptional derivative problem in Erdős #50.

## A sparse bank with no relevant overlaps

Fix \(\epsilon>0\), \(\lambda>2(1+\epsilon)\), and a positive integer \(k\). Put \(\alpha_i=\lambda^{i-k}\) for \(i=1,\ldots,k\). With \(t=\log\log P\) set \(\delta(t)=\min(\epsilon,1/a(t))\), and use the \(k\) bands
\[
\mathcal P_i(P)=\{p:P^{\alpha_i}<p\le P^{(1+\delta(t))\alpha_i}\}.
\]
Let \(E_P\) be the event of exactly one selected prime in each band. Do not impose any restriction outside those bands. Every fixed band has mean activation bounded above and below by positive constants. Indeed \(a(\log\log p)/a(t)\to1\) uniformly on the bank; Mertens with error \(O(1/\log x)\) gives
\(\sum_{p\in\mathcal P_i(P)}1/p=\log(1+\delta(t))+O(1/(\alpha_i\log P))\).
The maximum individual probability tends to zero. By the product formula for exactly one activation, each such event has probability bounded below, and by independence \(\mathbb P(E_P)\ge b>0\) for fixed \(\epsilon,\lambda,k\) and all large \(P\). Since all bands escape any finite set of prime coordinates, every event \(D'\) of positive probability satisfies \(\mathbb P(E_P\cap D')\ge b\mathbb P(D')/2\) eventually: approximate \(D'\) by a finite union of cylinders with error smaller than a fixed multiple of \(b\mathbb P(D')\) and use exact independence there.

Now freeze the entire outside configuration, including arbitrarily large primes. On \(E_P\), two different choices from the bands differ first in some \(i\). The function \(\log(u/(u-1))\) has derivative \(-1/[u(u-1)]\), so their \(i\)-th terms differ by at least \(P^{-2(1+\epsilon)\alpha_i}\). All later band differences together have absolute size \(O_k(P^{-\alpha_{i+1}})\), negligible relative to this, because \(\lambda>2(1+\epsilon)\). The statement is immediate for \(i=k\), where there are no later bands. Thus the selected sums, after adding the fixed outside value, are separated by at least \(\tfrac12P^{-2(1+\epsilon)}\). This exact carry guard needs only prime monotonicity and the quadratic size of a single derivative, not a lower bound on actual prime gaps.

For any one specified choice, the probability of all its band states is at most \((C a(t))^k P^{-\sum_i\alpha_i}\), by retaining just the probabilities that the named primes are selected. For any interval \(I\) of length \(r_P=P^{-2(1+\epsilon)}/4\), conditioning on the outside gives
\[
\mathbb P(S\in I,\ E_P)\le (C a(t))^kP^{-\sum_i\alpha_i}.
\]
No estimate on the outside sum is involved.

## Packing conclusion

A set \(D\) of positive mass requires \(\gg_{D,k,\epsilon,\lambda} P^{\sum_i\alpha_i}/a(t)^k\) intervals at that scale, by applying the preceding two inequalities to \(D'=\{S\in D\}\). Hence its upper box dimension is at least
\[
\frac{1-\lambda^{-k}}{2(1+\epsilon)(1-\lambda^{-1})}.
\]
Let \(k\to\infty\), then \(\lambda\downarrow2(1+\epsilon)\) and \(\epsilon\downarrow0\), to get 1. Every positive-mass set in any countable cover can be treated the same way; the countable-cover characterization gives packing dimension 1. If one uses arbitrary covering sets, pass to their closures, which have the same upper box dimensions. The conclusion also transfers under \(s\mapsto e^{-s}\) by localization to compact intervals with a bi-Lipschitz map.

The trick is that growing activation does not require a whole large prefix to stay on one rare entropy level. Each marked band is allotted only \(1/a(t)\) of a logarithmic width, so exactly-one events stay at positive probability; they are independent of the entire unmarked background, which can be conditioned out. The exponent ratio near two is the boundary between later choices that can and cannot mask the first disagreement.
