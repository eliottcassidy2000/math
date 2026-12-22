# The infinite-log-degree case of Mészáros Question 7.4

2026-12-22. This closes the remaining extended-real regime of our [finite-log-degree candidate](https://github.com/eliottcassidy2000/math/blob/e21e835b7e9bdebce1b744e20ddb0e8020f99f6e/research/nemenyi-meszaros-question74-log-degree-extension-natural-finite-trace-carrier.md). The specific published question is [Mészáros, Limiting entropy of determinantal processes, Question 7.4](https://arxiv.org/pdf/1905.11459#page=27). Combined with the massive interpolation and finite-trace conditional calculus, the following gives a proposed resolution for EVERY infinite connected locally finite unimodular random rooted simple unweighted graph, without soficity or a degree moment. External scrutiny and priority remain to be checked. For E log deg=infinity, both sides are positive infinity, established separately below. The simple-graph premise is used by the star estimate; parallel edges require a separate weighted statement.

## 1. A universal DPP random-past lower bound from one-site conditional coupling

Let X be a DPP of ANY positive contraction K on a countable set, and X_i a named site with probability p. Give every other site an independent uniform priority; at threshold t reveal its indicator with probability t, using the same reveal mask as part of the observation.

**Claim:** H(X_i | Bernoulli(t) random past) >= (1-t) H_2(p), and consequently its random-past entropy averaged over t is at least H_2(p)/2. Use natural logarithms throughout.

If p=0 or 1 this is immediate. Otherwise the DPP conditional kernels on the remaining sites are

    K^1 = K_rest - u u*/p,
    K^0 = K_rest + u u*/(1-p),

where u is the omitted off-diagonal column. Their difference is positive rank one, with trace ||u||²/(p(1-p))<=1 because K²<=K. The conditional identities follow by Schur complements of inclusion probabilities, then inclusion-exclusion. By [Lyons's stochastic domination theorem for positive-contraction discrete DPPs](https://arxiv.org/abs/math/0204325), the two conditional laws admit a monotone coupling on the countable remainder. This is a coupling at ONE named graph and site; no invariant coupling theorem or soficity is required. The expected number of sites where they differ equals the trace of the kernel difference, at most one. Sample the SAME independent reveal mask in that coupling. The two observed past configurations (including the mask) differ with probability at most t times the expected number of differing sites, hence at most t. Thus the TV between the observed past laws conditional on X_i=0 and X_i=1 is <=t.

For any binary-channel observation whose conditional laws have TV delta, their common subprobability has mass 1-delta. Realize that common part by a coin independent of X_i; when it occurs, the observation is independent of X_i. Conditioning on the coin only lowers entropy, giving H(X_i|observation)>=(1-delta)H_2(p). Apply this with delta<=t, and integrate over t.

This argument is valid even with infinitely many possible observed sites. In particular it bounds the random-past entropy from BELOW by half the sum of marginal entropies on every unimodular carrier; no entropy-continuity or infinite-degree dominated convergence is needed.

## 2. Infinite log degree forces infinite WUSF random-past entropy

For an ordinary unweighted edge e incident to o of degree d, its WUSF inclusion probability p_e is its wired effective resistance (the star-projection diagonal); p_e>=1/d. One elementary proof uses the grounded variational inverse with mass z>0 and the test vector supported only at o, giving p_e(z)>=1/(d+z), then z down to zero. Let m(o)=sum_(e incident o) p_e, the conditional expected WUSF degree at o. On infinite connected unimodular graphs E m(o)=2 by the incidence polar trace identity (or the standard expected-degree theorem). This does not require finite expected ambient degree.

For d>=2, at most 2m(o) incident edges can have p_e>1/2. For every other edge p_e in [1/d,1/2], binary entropy H_2(p_e)>=log(d)/d. Thus

    sum_(e incident o) H_2(p_e)
       >= log d - 2m(o) log(d)/d.

The same lower bound holds trivially at d=1. The corrective term has finite expectation because log d/d<=1/e and E m=2. Therefore E log d=infinity gives infinite expected marginal edge-entropy sum. Section 1 yields

    (1/2) E sum_(e incident o) h_random-past(WUSF,e)
         >= (1/4) E sum_(e incident o) H_2(p_e) = infinity.

This handles mass ZERO directly, bypassing the obstacle of passing the divergent massive entropy through a Fatou inequality in the wrong direction.

## 3. The classical return-probability term is universally integrable

For completeness, the tree-entropy expression in the question is well-defined in this regime, not infinity minus infinity. The following uniform bound uses only unimodularity, simplicity, and infinite local finiteness.

Let D be the degree operator, N=D^(-1/2)L D^(-1/2) the normalized Laplacian (spectrum in [0,2]), and let

    R_s(o)=<e_o,(L+sD)^(-1)e_o>,

equivalently the resistance from o to a cemetery ground with mass s*deg(v) at v. The normalized resolvent diagonal is

    <e_o,(N+sI)^(-1)e_o> = d(o) R_s(o).

The identity for unbounded D follows from the quadratic-form change of variables, or the effective energy variational definition. For 0<s<1 there is an absolute bound

    E[d(o) R_s(o)] <= C s^(-7/8).                       (1)

**Ray bound.** Every infinite connected locally finite graph contains an infinite simple ray starting at o. Use the first n=ceil(s^(-1/2)) ray vertices, send 1/n units of current to ground at each of them. Tree-edge energy <=n, grounding energy <=1/(ns) since every degree>=1. Hence R_s(o)<=3 s^(-1/2). For roots with d(o)<=s^(-1/4), this contributes at most 3 s^(-3/4) to the normalized resolvent.

**Many high-degree neighbors.** Suppose d(o)>s^(-1/4), and at least half of its d(o) *distinct* neighbors have degree>=s^(-1/8). Retain just those star branches and their grounds. Each branch has conductance s d(v)/(1+s d(v))>=s^(7/8)/2. Their parallel conductance is at least d(o) s^(7/8)/4. Hence d(o) R_s(o)<=4 s^(-7/8). Simplicity ensures distinct grounded branches; no mean degree estimate is used.

**Remaining roots.** These have d(o)>s^(-1/4) and more than half of their neighbors of degree<s^(-1/8). Mass transport sending one unit along each edge from such a root to its low-degree neighbors bounds their probability by 2 s^(1/8): each such root sends >=s^(-1/4)/2, and any receiving low-degree vertex gets at most s^(-1/8). The direct ground conductance at o always gives d(o) R_s(o)<=1/s. Thus the expected contribution from the remaining roots is <=2 s^(-7/8), proving (1).

Integrating (1) over 0<s<1 gives

    tau log[(I+N)/N] = integral_0^1 tau (N+sI)^(-1) ds < infinity,

by spectral Tonelli, so in particular tau log^-(N)<infinity (and there is no spectral atom at zero). Let S=I-N, the selfadjoint symmetrization of simple random walk. Its k-th diagonal is p_k(G,o), a nonnegative return probability. For r<1 the norm-convergent log series gives

    sum_(k>=1) r^k E p_k(G,o)/k = -tau log(I-rS).

As r increases to one, the left side increases. On the nonnegative part of the spectrum of S, the right integrands are dominated by -log(1-S); on negative spectrum they have absolute value <=log 2. The integrable normalized logarithm just proved gives a finite limit. Thus

    E sum_(k>=1) p_k(G,o)/k < infinity

with a universal upper bound, for arbitrary infinite locally finite unimodular simple graphs, including unbounded mean degree and nonsofic laws. This is an infinite-law averaged spectral bound via a ray/star mass transport, independent of finite approximation (compare [Lyons–Oveis Gharan's finite average spectral estimates](https://arxiv.org/abs/1211.0589)).

When E log deg(o)=infinity, subtraction of this finite expected return sum from E log deg(o) is legitimate and yields tree entropy +infinity. Section 2 proves the same value on the random-past side. When E log deg is finite, the previously established massive interpolation gives equality of finite values. Together the two regimes establish the proposed complete answer in the simple unweighted graph setting of the question.

## Three historical connections

* [Named CRT phase-mixture negative-dependence counterexamples](https://github.com/eliottcassidy2000/math/commit/716792d3ab1321876505af5b64ee08a55f2bd60b): scalar count laws cannot substitute for an actual conditional coupling. The rank-one difference of the TWO genuine conditional DPP kernels here is the load-bearing fact.
* [Rule 30 characteristic entropy / quadratic erasures](https://github.com/eliottcassidy2000/math/commit/c98fdbc2ad6ed23ac7ecaf7095748b5c4bf2a03b): charges the actual named address that remains hidden, not independent guesses about observations. Here the single site's conditional influence has at most one expected discrepant address, and Bernoulli reveal masks leave a precise common observation mass.
* [The 1440 framing posterior entropy constant](https://github.com/eliottcassidy2000/math/commit/1fdf39d9a2fc46da97e25ae7898c46cda60b7c74): isolates rare posterior tails explicitly. The ray/star/low-neighbor mass transport is the corresponding concrete tail split for the normalized resolvent, where a raw degree bound would have lost the entire infinite-log regime.

This note addresses a published determinantal-probability question, not Erdős #600. The finite-log-degree part and new universal log-tail proof merit independent external review. No literature priority claim.
