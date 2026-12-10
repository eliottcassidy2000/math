# Erdős #25: the shared-truncation covariance kernel

**PROVED, restricted.** Positive anchor collisions can be charged once on their whole joint support. In fact the positive covariance is bounded by an explicit covariance of two increasing functions on the same finite product space. This strengthens the [pivotal-prime bound](erdos25_pivotal_prime_collision_core_depth_erdos_20261210.md) in a second-moment sufficient criterion. It does not resolve [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## 1. Keep only the common truncation

Use the residual divisibility groups of the preceding note on a fixed fiber \(b\bmod M\), with Haar probability \(\mu_b\). For distinct anchors \(e,f\), write \(X_p,Y_p\) for the two residual depths at a prime used by both groups. Each depth has geometric tails \(p^{-i}\). Their centers differ at depth \(t_p=(v_p(e-f)-v_p(M))_+\). Put \(u_p=\min(t_p,D_e(p),D_f(p))\), where \(D_e(p)\) is the maximum residual depth used (possibly infinite). Let \(S=\{p:u_p>0\}\).

At \(p\in S\), the truncated depths at the two anchors coincide:
\[
W_p=\min(X_p,u_p)=\min(Y_p,u_p).
\]
The law \(\nu\) of \(W=(W_p:p\in S)\) is a finite product, with \(\Pr(W_p\ge i)=p^{-i}\) for \(1\le i\le u_p\). Let
\[
F(w)=\mu_b(A_e\mid W=w),\qquad G(w)=\mu_b(A_f\mid W=w).
\]
These are increasing in all coordinates: the depth given \(W_p<u_p\) is fixed, and at the last state it is at least \(u_p\). Their expectations are the original footprints \(\theta_e,\theta_f\). The kernel is
\[
\operatorname{Cov}_b(1_{A_e},1_{A_f})\le \operatorname{Cov}_\nu(F,G).
\tag{1}
\]

For the proof first take finite rule families, or simply fix the finitely many primes on which two finite prefixes depend. Conditional on \(W=w\), distinct primes keep independent coordinate-pair laws. At a prime off \(S\), either one group does not use it, or \(t_p=0\) and positive level tests for the two centers are incompatible. At a prime in \(S\) with \(w_p<u_p\), both depths are constant. With \(w_p=u_p<t_p\), at least one group never looks past \(u_p\) and is constant as a function of this prime. Finally, with \(w_p=u_p=t_p\), any tests for both centers strictly above \(u_p\) are disjoint. If a test is at or below \(u_p\), it is already constant on this conditional space. Thus in every case the coupled probability of simultaneous local threshold tests is no greater than the product of the two conditional marginal probabilities.

Replace the paired laws by independent marginals one prime at a time, keeping \(W=w\). With other depths fixed, each union is an increasing Boolean function of one depth, hence a threshold or a constant. The replacement cannot decrease its joint hit probability by the preceding comparison. At the end joint hits have probability \(F(w)G(w)\). Integrating gives (1). To include infinite unions, fix the finite set \(S\) and levels \(u_p\) calculated from the full families, apply the argument to finite prefixes using the *same* conditioning \(W\), and use monotone convergence. The argument at coordinates no longer used by a prefix then just falls in the constant case.

Equality holds, for example, when after conditioning on \(W\) the groups use disjoint sets of remaining random coordinates. The depth cutoff cannot generally be replaced by \(v_p(e-f)\) without subtracting the conditioning depth already spent on the core.

## 2. Two ways to price the kernel

**One pivotal bill for a group of colliding primes.** Delete every residual rule using at least one prime of \(S\), writing the remaining union as \(A_e^{(-S)}\). Define \(\alpha_e(S)=\theta_e-\mu_b(A_e^{(-S)})\), and similarly for \(f\). Given \(W=0\) every residual depth in \(S\) is zero, so \(F(0)=\mu_b(A_e^{(-S)})\). Let \(d_e=F(u)-F(0)\), with \(u=(u_p)\), and similarly \(d_f\). Center by subtracting the values at zero, not their means. The two nonnegative functions \(F-F(0)\) and \(G-G(0)\) are pointwise bounded by \(d_e,d_f\). Consequently
\[
\operatorname{Cov}_\nu(F,G)
\le \min\{d_f\alpha_e(S),d_e\alpha_f(S)\}-\alpha_e(S)\alpha_f(S)
\le \min\{\alpha_e(S),\alpha_f(S)\}.
\tag{2}
\]
One rare rule involving \(k\) colliding primes is charged once here.

**Keep matched interaction supports.** For \(T\subseteq S\) define the centered product component
\[
F_T=\sum_{U\subseteq T}(-1)^{|T|-|U|}\mathbb E_\nu[F\mid W_U].
\]
Define \(G_T\) similarly. Distinct components are orthogonal: a coordinate appearing in one support and not the other integrates the corresponding component to zero. Summing components gives back \(F,G\) by inclusion–exclusion. Therefore
\[
\operatorname{Cov}_\nu(F,G)
=\sum_{\varnothing\ne T\subseteq S}\langle F_T,G_T\rangle
\le \sum_{\varnothing\ne T\subseteq S}\|F_T\|_2\|G_T\|_2 .
\tag{3}
\]
Only shared support matters, not the total variation of either group's response separately. The inner products, as opposed to the norm bound, retain cancellations. The kernel (1) is finite even for infinite rule families. Its conditional probabilities are limits of their finite-prefix values, not necessarily computable to a given tolerance without separate tail control.

In the earlier variance criterion one may take the minimum of its prior pair bounds, (1), (2), and (3) as the upper bound for each off-diagonal pair. Indeed use (1) to bound the variance of \(\sum_e w_e1_{A_e}\) for finite nonnegative weights, and apply Chebyshev at zero. If variance is \(o((\sum_e w_e\theta_e)^2)\), the Haar union fills the fiber. Finite activated prefixes then give full relative logarithmic density there. Fibers with summable anchor footprints are still treated by the earlier harmonic comparison, with the same assumption \(1\le n-e\le Cn\) at active hits. No exchange between a growing core modulus and a logarithmic limit is needed here.

## 3. An unbounded separation from the sum of single-prime bills

Take \(M=1\), \(P\) a product of \(k\) distinct primes at least 7, and anchors 0 and \(P\). Use moduli \(2,P\) at anchor 0 and moduli \(3,5P\) at anchor \(P\); for the latter group one may set finite clocks beyond \(P\). All four moduli are distinct. The set \(S\) is the prime support of \(P\), each \(u_p=1\), and the only shared event used by either group is \(H=\{P\mid n\}\). The private primes 2, 3, and 5 are independent. Thus
\[
F=\tfrac12+\tfrac12 1_H,\qquad
G=\tfrac13+\tfrac{2}{15}1_H .
\]
The kernel is exact and equals \((1-1/P)/(15P)\). The smaller individual pivotal mass at **each** prime of \(S\) is \(2/(15P)\), since deleting that prime wipes out the whole rare rule. The previous single-prime sum is at least \( (6k/7)\,2/(15P)\). The previous multiplicative estimate \((P-1)\theta_e\theta_f\) is at least \((P-1)/6\); this is larger than the single-prime sum. Hence even the smaller of the two old bounds can overcharge by an unbounded factor. Formula (2) is already exact in this example. This is a separation between pair estimates, not a claim about existence of a logarithmic density outside the previous criterion.

Exact replay for \(P=1001\), enumerating the \(30P\) CRT residues:

~~~js
const P = 7 * 11 * 13, N = 30 * P;
let a = 0n, b = 0n, ab = 0n;
for (let n = 0; n < N; n++) {
  const x = n % 2 === 0 || n % P === 0;
  const y = (n-P) % 3 === 0 || (n-P) % (5*P) === 0;
  a += BigInt(x); b += BigInt(y); ab += BigInt(x && y);
}
const covNum = BigInt(N) * ab - a*b;
if (15n * BigInt(P)**2n * covNum !== BigInt(P-1)*BigInt(N)**2n)
  throw Error("covariance mismatch");
~~~
