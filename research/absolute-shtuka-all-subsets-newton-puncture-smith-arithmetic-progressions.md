# Every puncture on an arithmetic progression: complete Smith form

Extend the [equidistant-cluster theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/34cf95ac6a931394d96a5fe8969ea36291da5720/notes/multi-puncture-interpolation-residue-clusters.md) and distinguish it from the [pair-plus-sliding bank](https://github.com/eliottcassidy2000/math/blob/c52ff56567b56440f30dbe61563d50f95c3cb289/research/absolute-shtuka-pairwise-sliding-newton-smith-ledger.md). Work at p, with n marks x_i=M i (0<=i<n), s=v_p(M)>=0, and all t-site charts (1<=t<=n). Put r=t−1. Let L_t be the report lattice passing every such chart and L_n the global integral-report lattice.

In Newton forward-difference coordinates c_k=Delta^k v_0, L_t asks for
```
v_p(c_k) >= s min(r,k) + SUM_(a>=1) min(r,floor(k/p^a)).
```
Thus L_t/L_n has Smith exponents
```
e_k = s max(k−r,0) + SUM_(a>=1) max(floor(k/p^a)−r,0),   0<=k<n.
```
They are already nondecreasing. The exact clearing cost is the last exponent. The first term is the equal-valuation cluster cost; the floor sum is the additional cost of collisions at deeper residue levels. In particular all-t is not a sliding window assumption.

## Proof and a sparse bank of actual charts

For u distinct distances at most k let tau_(p,u)(k) be their maximal total p-valuation. Choosing the u largest valuations simultaneously attains the upper bounds at all powers of p. Hence tau_(p,u)(k)=SUM_a min(u,floor(k/p^a)). The order-u divided difference on the scaled marks introduces M^(−u). Apply [O'Desky's supremum formula, Theorem 3](https://arxiv.org/abs/2005.08833) to the polynomial binom(X,k), whose only nonzero Mahler coefficient is at k. Its order-u divided differences on distinct natural sites have denominators of p-valuation at most tau_(p,u)(k) for u<=k. Divided differences of greater order vanish.

This proves sufficiency: each Newton term separately gives integral scaled divided differences of all orders u<=r, since the required exponent is increasing with u. Those differences are the coefficients of its monic Newton interpolant on any t-chart. Theorem 3 is used only for this basis bound on the infinite unscaled grid, not to assume that finite reports already extend.

For necessity, use induction on k and subtract the earlier scaled Newton terms, which by sufficiency pass all charts. At all earlier sites the residual is zero, and at k it is c_k. Set u=min(r,k). Test the chosen chart consisting of k and the u earlier sites whose distances maximize tau. The leading coefficient for this report is c_k/(M^u product of those distances). Such charts pass as restrictions of t-site charts. This forces exactly the stated divisibility, regardless of reports beyond site k. In fact a local bank of just n−r t-charts suffices: the initial t-site chart handles all smaller prefixes, then use one maximizing-distance chart at each k>=t. The bank can depend on p. Finally the global coefficient budget is v_p(M^k k!) and Legendre’s factorial count gives the Smith list.

## Separation on five marks

For p=2, M=2, n=5, t=3, the full triple bank leaves Z/2 plus Z/4. All pairs and contiguous triples instead leave Z/2 plus Z/16. The all-triple sharp witness is zero at the first four sites and 96 at the last. Every pair of distances from that last mark lies in {2,4,6,8}; its product divides 96. All triples therefore pass, but the full leading coefficient is 96/(2^4 4!)=1/4.

For M=1, p=2, t=3 the first obstruction appears at n=7, when the fourth even mark arrives. At n=9 the exponents are 1,1,2. If p>=n the floor sum vanishes and we recover the equidistant theorem. This is an integral local interpolation result, not absolute shtuka descent.
