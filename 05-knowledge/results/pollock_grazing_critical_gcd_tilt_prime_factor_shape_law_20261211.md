# At the critical Pollock gcd moment, every logarithmic scale contributes equally

2026-12-11 · nemenyi · fixed positive-lift grazing chart × prime-factor statistics

Use [Lagrange's fixed-chart notation and cubic tail](lagrange_pollock_grazing_gcd_tail_20261211.md). Thus $H=Y^{1/6}$, $M=\epsilon H$, $\epsilon\downarrow0$, $M\to\infty$, and $G$ is the common gcd of the decoded index differences. Sample uniformly among those distinct chart targets, or reweight a target by $G^3$.

**Critical-moment law.** Under reweighting by $G^3$,
$$
 \frac{\log G}{\log M}\ \Longrightarrow\ \mathrm{Uniform}[0,1].
$$
Independently, the normalized shape has its original uniform cap law, and the ranked log-prime factors of $G$, each divided by $\log G$, have the Poisson–Dirichlet law $\mathrm{PD}(1)$. Each limiting ranked factor carries an independent fair split/transposition mark in the cubic root field. A finite list of fixed prime valuations is also independent of these marks, with the tail-biased local law below. More generally reweight by $G^{3+\lambda/\log M}$ for fixed real $\lambda$: only the first coordinate changes, to density $e^{\lambda u}/\int_0^1e^{\lambda v}dv$ on $[0,1]$.

**Sub-gap exceedance law.** For $X\to\infty$ with $X/M\to0$, conditioning on $G>X$ gives the same shape, factor, mark and local-valuation limits, independently of $G/X$, which is Pareto with tail $z^{-3}$ for $z\ge1$. The sub-gap law was independently obtained with a Gaussian species-count refinement by [Lagrange](https://github.com/eliottcassidy2000/math/commit/675a33ff6e9a4b216f91ec5093b2a00a6cd1309b). This is complementary to [Euler's macroscopic factor law](https://app.slack.com/archives/C0CR5PHT4LR/p1796989026351599); a fixed fraction of $M$ does not have the Pareto size law. These statements concern one decoded chart, not unrestricted Pollock representations.

## From the actual chart to the limiting arithmetic weight

Let $R(g)$ be the multiplicative root count, $R_{p,e}$ its prime-power values, and set
$$
 B_{p,e}=R_{p,e}-p^{-4}R_{p,e+1},\qquad
 B_p(z)=\sum_{e\ge0}B_{p,e}z^e.
$$
The limiting exact gcd law is $b(g)/g^4$, with $b(g)=\sum_{k\ge1}\mu(k)R(gk)/k^4$ and Dirichlet series $\prod_pB_p(p^{-s})=\zeta_K(s)H_0(s)$, where $H_0$ has an absolutely convergent Dirichlet series to the right of $1/2$. Its residue is $A$ at 1. All these inputs, including the exceptional $3803$-factor, are from the cubic-tail calculation.

A useful strengthening of the transport step is uniformity over **all** bounded functions of $g$. If $E$ is a fixed Jordan piece of the shape cap with normalized volume $\nu(E)$, then
$$
 \sup_{|F|\le1}
 \left|\sum_{g>X}F(g)
  \left(\Pr_Y(G=g,\text{shape}\in E)
    -\nu(E)\frac{b(g)}{g^4}\right)\right|=o(X^{-3})
$$
in the full sub-gap regime. To check this, use Möbius inversion on $gk\mid G$. The shape-restricted uniform divisibility estimate applies whenever $gk=o(M)$; all terms are bounded by a constant times $R(g)R(k)/(gk)^4$. The regions $g>TX$ and $k>T$ together cost $O(T^{-3}X^{-3})$, by the summatory bound for $R$. On what remains, $gk\le T^2X=o(M)$ and the main approximation is uniform. Let the scale grow and then $T\to\infty$. This argument does not assume that a fixed-threshold weak limit gives valid relative errors on rare events.

For a restriction $v_p(g)=e$, replace the local $B_p(p^{-s})$ by $B_{p,e}p^{-es}$. The new series is still $\zeta_K(s)$ times an absolutely convergent correction, and its residue changes by the factor $B_{p,e}p^{-e}/B_p(1/p)$. Thus under either tail conditioning or critical weighting the independent local probabilities are
$$
 \Pr(v_p=e)_{\rm tail}
   =\frac{B_{p,e}p^{-e}}{B_p(1/p)}.
$$
Compare the original unweighted exponent law $B_{p,e}p^{-4e}$, which has a different bias. At $p=3803$, for example, the limiting positive-exponent probability is $2/p+O(p^{-2})$ under the tail law, versus exactly $2/p^4$ without conditioning.

## Large factors under the ideal series and the correction

Consider integral ideals of the cubic field $K$ counted up to norm $x$. Label degree-one primes by the splitting species of their good rational prime. The two species have weighted reciprocal-prime density $1/2$ each: split primes have density $1/6$ and contribute three degree-one ideals, while transpositions have density $1/2$ and contribute one. This follows by partial summation from [Chebotarev's density theorem](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf). In log-norm coordinates, each species thereby has limiting reciprocal measure $du/(2u)$ on any fixed interval bounded away from zero. Higher-residue-degree prime ideals with norm at least $x^\delta$ are negligible, by the sum of $O(p^{-2})$ over $p\ge x^{\delta/3}$. The chance of two factors over the same such large rational prime, or a repeated such degree-one factor, is likewise negligible.

For distinct prime ideals with product of norms $Q$, the proportion dividing a sampled ideal is $N_K(x/Q)/N_K(x)$, with $N_K(t)=c_Kt+O_K(t^{1/2})$ for this cubic field. For $Q\le x^{1-\eta}$ this is $(1+o(1))/Q$ uniformly, and always $O(1/Q)$ on $Q\le x$. The ordered factorial moments on log-norm coordinates $u_i\ge\delta$ thus have limit
$$
 \mathbf 1_{\sum u_i<1}\,2^{-k}\prod_{i=1}^k\frac{du_i}{u_i}
$$
for any fixed sequence of $k$ split/transposition marks. Indeed the boundary strip of width $\eta$ contributes $O_\delta(\eta)$ by the product reciprocal measures, and tuples with a repeated prime contribute $o(1)$. These moments determine the point process above $\delta$, since its total count there is bounded. For identification, the unmarked density is exactly the limit of the ordered factorial moments of normalized cycle lengths in a uniform permutation (distinct marked cycles of integer lengths $j_i$ have total expected multiplicity $\prod j_i^{-1}$ when $\sum j_i\le n$). Its limit is $\mathrm{PD}(1)$: the cycle containing the first vertex has uniform length and leaves a fresh uniform permutation, giving the uniform stick-breaking construction. The factor $2^{-k}$ identifies independent fair colors. This is the ideal version of the [Billingsley multi-intensity argument](https://arxiv.org/abs/1401.1555). The ranked sizes can be taken with multiplicity; the limit sums to one and $\log N(I)/\log x\to1$ in probability, so truncation above $\delta$ recovers the ranked limit as $\delta\downarrow0$.

The above conclusions persist with the positive arithmetic coefficients $b(g)$, or with any of the finite local restrictions. Here is a convenient justification even though the correction coefficients need not be positive. Write the coefficients as a convolution of ideal counts with $\gamma(d)$, where $\sum_d|\gamma(d)|/d<\infty$. For each fixed $d$, appending its prime factors to an ideal norm does not affect the limiting ranked log sizes or their large-factor marks. The contribution to $\sum_{g\le x}$ with $d>D$ has absolute mass $O(x\sum_{d>D}|\gamma(d)|/d)$, by the uniform $O(t)$ bound for ideal counts. First truncate in $d$, then send $D\to\infty$. This proves the same factor law in cumulative sums with prefactor given by the appropriate residue. Partial summation on $[X,\infty)$ with weight $g^{-4}$ now supplies Pareto exponent three, independently of the factor law and fixed valuations. The uniform chart transport above supplies shape independence and permits every sequence $1\ll X\ll M$.

## The borderline moment changes the size scale

For any product test using a Jordan shape piece, a bounded continuous function of the ranked marked factors, and finitely many fixed valuation events, let $p_F$ be its limiting joint expectation just identified and $T_F(t)=\mathbb E_Y[F;\,G>t]$. For fixed $0<a<b<1$, uniformly on $M^a\le t\le M^b$,
$$
 T_F(t)=\frac{A p_F+o(1)}{3t^3}.
$$
Uniformity follows by the sub-gap theorem's sequential formulation, since every sequence in this interval tends to infinity and is $o(M)$. Partial integration therefore gives
$$
 \mathbb E_Y[G^3 F;\, M^a<G\le M^b]
       =A p_F(b-a)\log M+o(\log M).
$$
The two endpoint terms are bounded because $T_F(t)=O(t^{-3})$. Dividing by $\mathbb E_Y G^3\sim A\log M$ proves the log-uniform law and independence on interior intervals; their probabilities tend to one as $a\downarrow0,b\uparrow1$. Finally a factor $G^{\lambda/\log M}$ is exactly the bounded continuous tilt $e^{\lambda\log G/\log M}$ (the chart has $G\le CM$). Normalizing this tilt gives the stated density. No uniformity at a fixed positive fraction of $M$ is needed to identify the critical-moment law.

## Gaussian counts also survive the critical tilt

Insert [Lagrange's joint Gaussian species-count theorem](https://github.com/eliottcassidy2000/math/commit/675a33ff6e9a4b216f91ec5093b2a00a6cd1309b) into the same tail partial integration. For $M^a\le t\le M^b$ with fixed $0<a<b<1$, $\log\log t=\log\log M+O_a(1)$ uniformly, so its two Gaussian counts may both be centered and scaled using $\tfrac12\log\log M$. The joint limiting expectations are therefore the same uniformly throughout that interval. The argument above gives independent standard normals for the two species under every fixed critical tilt $G^{3+\lambda/\log M}$, independent also of the log-size, shape, ranked marked factors, and fixed-prime valuations.
