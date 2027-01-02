# The physical 7/4 crossover at full ternary depth, with spare digits

Use the notation and [marked hitting-time CLT](https://github.com/eliottcassidy2000/math/blob/69ab2562bc8e872ec3c95b1013b5dc9bd8267f6f/research/collatz-greedy-inverse-seven-four-exact-overshoot-and-physical-clt.md) for the least fertile odd inverse. The [unmarked three-root calculation](https://github.com/eliottcassidy2000/each-problem/commit/54cf42c54c37bab53b02fa5e57f3e9a7d7199125) gives the same overshoot constants. Keep the initial state fixed. Let $P_X$ be uniform on the corresponding odd units in $[X,2X]$, $P$ the conditional ternary Haar law. The denominator of a depth-$n$ event costs $3^{n+1}$, but a **first** hit cannot spend the entire tail mass at that depth.

**Uniform finite-time comparison.** For every event $A$ of first hit by $N$ that is resolved at the hit (any union of stopped cylinders), for $X$ large,
$$
|P_X(A)-P(A)|\ll r^d\,\frac{3^N}{X\sqrt B}.
$$
Here $d=B+4h_0$, $r=1/u_*$, and $u_*>1$ solves $(u^3+u^{-1}+u^{-9})/3=1$. This is uniform in the integer horizon, threshold and extra marks. The comparison is additive relative to the full rare-event scale $r^d$, not relative to arbitrarily thin subevents.

**Proof.** On $\tau=n$ the iid sum $S_n$ with increments $3,-1,-9$ lies in $[d-4,d+2]$, and $n\ge B/3$. Tilt each step $a$ to probability $u_*^a/3$. At a given sum $s$ the old probability is the tilted probability times $r^s$. Under the tilt every point mass is $O(n^{-1/2})$: expose which letters are $-9$; the number of other positions is binomial of fixed positive proportion and, except with probability $O(1/n)$ by Chebyshev, is at least half its mean. Given the exposed pattern the remaining sum is a shifted scaled binomial with fixed parameter in $(0,1)$; apply the elementary maximum-binomial-mass bound from Stirling. Hence $P(\tau=n)\ll r^d/\sqrt B$. At each $n$ separately, the relative shell count error on any union of selected depth-$n$ cylinders is $O(3^n/X)$ by counting odd representatives of each residue modulo $3^{n+1}$. Sum the geometric series, rather than charging all hits the final denominator.

**Consequences.** Put $L=\log_3 X$ and choose $N=\lfloor L\rfloor$ or add up to $(1/2)\log_3 B-\omega(1)$ further positions. For integer thresholds
$$B=\mu L+b\sqrt L+o(\sqrt L),\qquad b\in\mathbb R,$$
with $\mu,\sigma^2$ the tilted mean and variance, each overshoot $j=0,1,2$ has physical probability
$$
P_X(\tau\le N,C_\tau=B+j)=(a_j\Phi(-b/\sigma)+o(1))r^d,
$$
where $\Phi$ is the standard normal CDF. Indeed the standardized cutoff $(N-d/\mu)/\sqrt{d\sigma^2/\mu^3}$ tends to $-b/\sigma$, and the comparison error is $o(r^d)$. So at $B=\mu L+O(1)$ precisely **half** the asymptotic Haar hitting mass is seen by full ternary depth. Below it by $\omega(\sqrt L)$ with $B\to\infty$ the ratio tends to one; above by $\omega(\sqrt L)$ it tends to zero (for $B=O(L)$). The comparison holds jointly with the final state or an arbitrary stopped prefix test.

At fixed $b$ the physical standardized time conditional on success in the scan and on $j$ therefore converges to a normal truncated above at $-b/\sigma$. The log size gain is the affine transform from the linked proof: the correction is uniformly negligible since $N2^{(B+2)/4}=o(X)$. These assertions concern what the finite scan sees; they do not classify later physical hits or prove Collatz convergence.
