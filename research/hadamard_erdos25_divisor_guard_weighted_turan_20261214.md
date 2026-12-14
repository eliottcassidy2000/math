# Weighted divisor screens recover ordinary Turán density

In the [divisor-screen hierarchy](https://github.com/eliottcassidy2000/abstract-structures/commit/bd1914d957525f04031bb4da694d2965d1eb1eb5), take one prime packet P with rows q·∏_(p in T)p for every k-set T in P and all q in an auxiliary prime bank of divergent reciprocal sum. Exclude period 1 and permit width at most r, with 2≤r<k. Write w_p=1/p, s=Σw_p≤1, ρ=max w_p/s, and e_r=Σ_(|R|=r)∏_(p in R)w_p. The optimal reciprocal bill is
```
(1−π(K_k^(r))) s^r/r! + O_r(ρ s^r),
```
with π the ordinary r-uniform Turán density. This is a screen cost, not the density of covered integers.

**Exact reduction.** For every T a finite-cost bank must purchase a pure guard supported inside T: otherwise paying for infinitely many individual auxiliary q costs at least a divergent constant times Σ_q 1/q. Conversely pure coverage of all T suffices. Replace each bought pure h-set with h<r by all of its r-extensions in P. This still covers every previously covered k-set; its cost is at most s^(r−h)/(r−h)! times the original, hence no larger. Thus the optimum is e_r less the maximum weighted edge mass of a K_k^(r)-free r-graph on P.

**Mass may be highly uneven.** Each weighted free graph blows up to an ordinary graph with vertex-class proportions w_p/s. A clique cannot repeat a class, so the blow-up is free. Its limiting ordinary density is r! times the weighted edge mass divided by s^r, giving an upper bound πs^r/r! on free mass. For the reverse inequality, take a near-extremal ordinary free graph on N colors. Color each prime independently uniformly. Keep a set only when its colors are distinct and form an edge. This is free and its expected weight tends to πe_r as N→∞. Finally 0≤1−r!e_r/s^r≤binom(r,2)ρ by an independent-draw collision bound. Neither estimate needs comparable prime sizes.

**Fractional contrast.** The fractional r-guard bill is (s^r/r!)/binom(k,r)+O_(k,r)(ρs^r). Constant purchases of weight 1/binom(k,r) give the upper bound. Drawing k primes independently proportional to w and applying fractional coverage on distinct outcomes gives the lower bound: distinctness has probability at least 1−binom(k,2)ρ, and a given r-set occurs with probability at most (k)_r∏w_p/s^r.

For r=2 the integral bill is asymptotic to s²/[2(k−1)] and the ratio to the fractional bill is k/2. For r=3,k=4 the conjectural bill is (4/9)·s³/6 and the conjectural ratio is 16/9, equivalent to the ordinary [Turán tetrahedron conjecture](https://arxiv.org/abs/2609.27495), not the different uniform-density problem. Hence the four-digit packet keeps the tetrahedron obstruction even with arbitrary small-max-weight prime palettes. Fractional coverage by itself cannot read its constant.
