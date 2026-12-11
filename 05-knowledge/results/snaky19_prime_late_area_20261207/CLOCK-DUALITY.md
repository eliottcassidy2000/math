# One advice bit recovers most of the positive prime debt

On a band $[Z,2Z]$ a clock with signed deficit $F$ has positive cost $\int F_+$. Equivalently a test may choose a measurable time mask $0\le g(t)\le1$ and collect $\int gF$; the best test uses the times at which the clock is late. What if someone who sees the entire ledger can send the tester just **one bit**? The tester fixes two masks before seeing the ledger, then uses the bit to choose one. All payoffs below are expectations over the specified conductor ensemble. This advice changes the test while retaining the distribution of conductors. [Actual transport cost on the band](../grh_vitali_late_transport_atlas_20261208/README.md) · [Entropy cost of changing that distribution](EXTREME-DEBT.md)

**PROVED, finite band.** For the horizontally centered arithmetic receipts $X(t)=B_q(t)-\mu_d(t)$, the optimal advice is whether the **whole signed area** $S=\int_Z^{2Z} X(t)\,dt$ is positive. Use the whole band if it is and the empty mask otherwise. This is optimal among all binary messages about all primes and all pairs of time masks. Its expected payoff is $\tfrac12\mathbb E|S|$. The result uses the horizontal limiting law of admissible prime conductors at each fixed band, where the exact prime weights give
$$
 X(t)=\sum_p \varepsilon_p w_p(t),\qquad w_p(t)\ge0,
$$
with independent fair signs. It includes the odd prime-power weights. [Receipt formula and conductor sampling](INFORMATION.md)

For the original deficit $F(t)=t/\varphi(q)-\mu_d(t)=b(t)+X(t)$ put $b(t)=t/\varphi(q)-B_q(t)$ and $V_0(F)=\int b_+$. This is the best expected payoff with no message. The exact one-bit improvement is
$$
 V_1(F)-V_0(F)
 =\frac12\sup_{|h|\le1}
 \left\{\mathbb E\left|\int h(t)F(t)\,dt\right|
                  -\int |h(t)|\,|b(t)|\,dt\right\}. \tag{1}
$$
In particular
$$
 \frac{\mathbb E|S|-\int|b|}{2}\ \le\ V_1(F)-V_0(F)
 \ \le\ \frac{\mathbb E|S|}{2}. \tag{2}
$$

**Proof.** For two fixed masks $g_0,g_1$ an unrestricted encoder selects their larger payoff. Randomization cannot increase this maximum. With $h=g_1-g_0$, use $\max(u,v)=(u+v+|u-v|)/2$. At fixed $h$, the sum $g_0+g_1$ ranges pointwise from $|h|$ to $2-|h|$. Optimizing its integral against $b$ gives $2\int b_+-\int |h||b|$ and proves (1). Put $c_p=\int w_p$. The coefficient $c_p(h)=\int h w_p$ satisfies $|c_p(h)|\le c_p$. For independent fair signs,
$$
 \mathbb E\left|\sum_p c_p(h)\varepsilon_p\right|
 \le \mathbb E\left|\sum_p c_p\varepsilon_p\right|.
$$
Indeed averaging over one sign gives $(|x+a|+|x-a|)/2=\max(|x|,|a|)$, so each coefficient can be enlarged in absolute value. The triangle inequality gives the upper bound (2) and $h=1$ gives the lower by symmetry and convexity. At $b=0$ the two coincide, and the claimed masks attain the value. Without seeing any primes the centered payoff is zero.

## The fraction on actual growing bands

**PROVED.** Write $V=Z\log Z/\varphi(q)$ and normalize payoffs by $Z\sqrt V$. In the horizontal centered experiment the full-information limit is $2(2^{3/2}-1)/(3\sqrt{2\pi})$, whereas the one-bit limit is $\sqrt{(4/3)/(2\pi)}$. Their ratio is
$$
 \frac{\sqrt{4/3}}{\int_1^2\sqrt u\,du}
 =\frac{\sqrt3}{2^{3/2}-1}=0.94729004\ldots .
$$
This uses the established Brownian path limit: the variance of its signed band integral is $\int_1^2\int_1^2\min(u,v)\,du\,dv=4/3$, and $\mathbb E W(u)_+=\sqrt{u/(2\pi)}$. The fourth-moment or integrated second-moment bounds justify taking expectations. For the original deterministic clock, the same leading fraction holds using the packet's fixed-$q$ critical-line input to bound $\int_Z^{2Z}|b(t)|dt\ll_q Z^{3/2}$. Perturbing the clock changes the one-bit value and the full-information value by at most this deterministic integral, an $O_q(1/\sqrt{\log Z})$ normalized error. Even the centered whole-band versus empty-band action, selecting by the actual signed area, therefore attains the leading actual-clock value. [Base-clock limit](INFORMATION.md) · [Deterministic centering error](EXTREME-DEBT.md)

**PROVED for arbitrary message budgets.** The centered conclusion persists unconditionally in the simultaneous sample $X_0<d\le2X_0$, $Z\to\infty$, $Z\le(\log X_0)^B$ for each fixed $B$. The lower-scale constraint needed to recover the full word of prime signs is unnecessary for optimal mask payoffs. More generally regard the path on $[1,2]$ as a random element of $L^1$ with law $P$ and finite expected norm. Denote by $v_M(P)$ the optimal expected payoff over all menus of at most $M$ masks. For any two path laws,
$$
 \sup_{M\ge1}|v_M(P)-v_M(Q)|\le W_1(P,Q)
$$
using $L^1$ distance as the transport cost. For fixed masks the maximum of their linear payoffs is 1-Lipschitz. Couple the two paths, integrate this bound and take the two suprema in either order. The same proof covers the unlimited menu since $f\mapsto\int f_+$ is 1-Lipschitz.

The bound also holds uniformly for all mutual-information budgets $R$ when the allowed action is a random mask $G$ with $I(f;G)\le R$. In any coupling of paths $f,f'$, sample the original feasible mask given $f$. Data processing gives $I(f';G)\le I(f;G)$, and the payoff changes by at most $\mathbb E\|f-f'\|_1$. Reverse the roles to get both directions. The masks can be given the weak-star Borel structure of the bounded unit interval in $L^\infty$, a compact metrizable action space on this finite band. Messages using more of the prime ledger than its deficit path still induce a channel from that path with no larger mutual information.

The packet's simultaneous path convergence and bounded second moments of the $L^1$ norm imply convergence in $W_1$ to Brownian motion: convergence in law plus uniform integrability of the distance to zero is sufficient on this separable space. This proves uniform convergence of these optimized payoffs even for growing menus or changing information budgets. A two-element message alphabet and a mutual-information limit are distinct restrictions; the exact two-mask calculation above uses a binary message. [Simultaneous path theorem and the sign-word information threshold](GROWING-CLOCKS.md)

## A finite arithmetic band where the signed-area bit is useless

**FINITE-EXACT signs and shapes.** Choose $q=18480$, $Z=9500$ and give equal weight to the two admissible prime conductors $d=46199$ and $341879$. The sole integer $n>1$ through $2Z=19000$ with $n\equiv1\pmod q$ is the prime $p=18481$. Its Legendre symbols at these conductors are $+1,-1$. With $\varphi(q)=3840$ the actual two deficits are therefore
$$
 F_+(t)=t/3840,\qquad F_-(t)=t/3840-2\log(p)\,\mathbf1_{t\ge p}.
$$
The second becomes negative at $p$ and stays negative to the band end. Nevertheless **both signed band integrals are strictly positive**. They are $3Z^2/7680=35253.90625$ and $3Z^2/7680-2(2Z-p)\log p\approx25056.08$. The signed-area bit is constant and yields exactly the no-message optimum, the initial mask $[Z,p)$. One bit identifying whether the prime actually paid attains the full-information value by choosing between $[Z,p)$ and the whole band. It improves expected payoff over the best constant message by $((2Z)^2-p^2)/15360\approx1266.45$. Thus an exact finite-band transfer from the centered product model to the actual deadline clock would be false. The limiting fraction allows the deterministic centering error explicitly.

Run `python3 -B 05-knowledge/results/snaky19_prime_late_area_20261207/clock_duality.py` to verify primality, character signs and the two ledgers. The arbitrary-menu comparison controls optimal expected transport tests; fixed-conductor area bounds still require the arithmetic hypotheses of the fixed-clock theorem.
