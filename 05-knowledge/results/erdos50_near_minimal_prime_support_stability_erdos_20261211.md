# Erdős #50: near-minimal prime support forces almost-squaring runs at 3/4

**PROVED deterministic refinement.** The denominator-growth support threshold near \(3/4\) is rigid: a finite totient product reaching precision \(h\) with only \(D\) extra factors above \(\log_2\log(1/h)\) has only \(O_\epsilon(D+1)\) factors outside near-squaring single-prime steps of its prescribed greedy decomposition. This restricts one part of the retained atom problem; it does not bound all the small-ball mass or determine a derivative.

The starting block rule is Euler's support-threshold argument, also discussed in [Kaczynski's prime-tail reduction](https://github.com/eliottcassidy2000/math/blob/2f974b9839ce65ee60859670c6b7fc1eeb93050a/05-knowledge/results/kaczynski_erdos50_sharp_derivative_scale_prime_tail_20261211.md). [Erdős #50](https://conjectures.io/problems/erdos50-erdos-50) itself asks about finite positive derivatives of the totient-ratio distribution, not about approximation by one product.

## Statement

Suppose distinct primes \(p_1<\dots<p_k\) satisfy
\[
 \left|\prod_{i\le k}(1-1/p_i)-3/4\right|\le h,\qquad 0<h<1/16.
\]
Start with \(Q=1\). While \(Q<1/(8h)\), take the next \(\ell\) primes, where \(\ell\ge1\) is least such that the \(\ell\)-th remaining prime is at most \(16Q\ell^2\). Multiply \(Q\) by all these primes. Let \(j\) be the number consumed when the procedure stops. For \(0<\epsilon<1\), call a block bad if either \(\ell\ge2\), or \(\ell=1\) and the chosen prime is \(<Q^{1-\epsilon}\) at the start of that block. Let \(B_\epsilon\) count **all primes in bad blocks**, not just blocks. Write
\[
 L=\log(1/h),\qquad \rho_\epsilon=\max(\sqrt3/2,1-\epsilon/2).
\]
There is an absolute constant \(C\) such that
\[
 (k-j)+B_\epsilon\log_2(1/\rho_\epsilon)
 \le k-\log_2 L+C. \tag{1}
\]
Every good step appends a prime \(p\in[Q^{1-\epsilon},16Q]\). Thus at support within a fixed additive distance of \(\log_2 L\), all but a bounded number of the primes occur in good consecutive runs. If \(p,p'\) are successive in one run, then
\[
 16^{-(1-\epsilon)}p^{\,2-2\epsilon}\le p'
       \le16p^{(2-\epsilon)/(1-\epsilon)}.
\]
These bounds use the actual prime-product prefix, not just rational denominator length.

## Proof

The prime 2 cannot occur because the final product would then be at most \(1/2\). At an interim prefix the product \(P\) has odd denominator dividing \(Q\), so it differs from \(3/4\) by at least \(1/(4Q)\). If \(Q<1/(8h)\), monotonicity and the final error bound imply \(P\ge3/4+1/(4Q)\): the other side is too far below the final product. Thus the remaining factors must remove at least \(1/(8Q)\) from \(P\). Their total effect is at most the sum of their reciprocal primes. If every remaining \(p_\ell>16Q\ell^2\), that sum is at most \(\zeta(2)/(16Q)<1/(8Q)\), a contradiction. This proves the block rule always exists until stopping.

If a block starts at consumed index \(u\) and has size \(\ell\), put \(W_u=2^{-u}\log Q\). At its end,
\[
 W_{u+\ell}\le \frac{\ell+1}{2^\ell}W_u+
              \frac{\ell\log(16\ell^2)}{2^{u+\ell}}.
\]
For every \(\ell\ge2\), \(\ell+1\le 3^{\ell/2}\) (equality at two, then the right side grows faster). The multiplier is therefore at most \(\rho_\epsilon^\ell\) on a multi-prime block. At a slow singleton the true multiplier is at most \(1-\epsilon/2\), also at most \(\rho_\epsilon\); use the same nonnegative additive upper error. Good singletons have multiplier at most one.

Unroll the recurrence, factoring out \(\rho_\epsilon^{B_\epsilon}\). For a block ending at \(v=u+\ell\), the additive term times the reciprocal of the bad-prime factors seen through that block is at most
\[
  \frac{v\log(16v^2)}{(2\rho_\epsilon)^v}.
\]
The endings \(v\) are distinct and the sum is absolutely bounded uniformly in \(\epsilon\) since \(2\rho_\epsilon\ge\sqrt3\). Starting from \(W_0=0\) gives \(W_j\le C_1\rho_\epsilon^{B_\epsilon}\). At the stop \(\log Q\ge L-\log8\ge L/4\) for \(h<1/16\), so taking binary logarithms proves (1). The two-prime run inequalities follow by applying the good-step bounds at \(Q\) and then at \(Qp\).

## A probabilistic use and its limitation

In the independent prime model, condition on a fixed starting prefix of product \(Q\), and count continuations of \(t\) successive good singletons. For fixed \(\epsilon<1/2\), choose \(-\log(1-\epsilon)<\eta<1\). For sufficiently large \(Q\) the reciprocal mass of primes in \([Q^{1-\epsilon},16Q]\) is at most \(\eta\), by the prime harmonic estimate with error tending to zero across this interval. The same holds at every later prefix. The expected number of selected increasing continuations of length \(t\) is at most \(\eta^t\), by iterating the weighted sum; hence so is the probability that there is one. This is a bound from a **fixed** prefix, not after selecting a favorable prefix out of all possible earlier atom configurations. The derivative-scale problem still requires summing over starting and exceptional blocks and the larger-support part of the prime distribution.
