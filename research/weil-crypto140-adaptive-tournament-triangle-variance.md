# Exact adaptive triangle-score variance at two, three and four reads (directory 140)

[Source introduction](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000140-aaronson-ambainis-proof/README.md) motivates the relation between bounded-degree functions, influence and query averages. Here the target is a concrete degree-two random tournament statistic. No quantum simulation or Aaronson–Ambainis proof is independently verified.

Let a uniform random named tournament on n vertices have independent fair arc orientations y_uv=−y_vu in {±1}. Write
  S=Σ_v Σ_{unordered u,w≠v} y_vu y_vw,
  #cyclic triangles=(binom(n,3)−S)/4.
Indeed a transitive triple contributes +1 to S while a cyclic triple contributes −3. All wedge monomials are distinct degree-two Fourier characters, so Var(S)=3 binom(n,3).

A query reads one previously unread edge sign. For an adaptive transcript let s_v be the sum of outgoing signs already read at v and let M be the conditional expectation of S. Independent untouched signs are still fair under a transcript (query choices are functions of previous answers). Thus M sums just the wedges whose two edges have been read. Reading uv changes M by y_uv(s_u−s_v). Its conditional mean is zero, and its conditional variance is (s_u−s_v)². The optimal mean-square estimator is M; the explained variance is E M², obtained by summing these martingale variance increments.

**Theorem.** For every n≥5 the exact maximum explained variance of S at query budgets 1,2,3,4 is respectively
                         0, 1, 5, 10.
At n=4 it is 0,1,5,9. By contrast for fixed q≤n−1 the exact maximum is binom(q,2): every unordered pair of read edges contributes only if they share a vertex, and a q-edge star realizes all pairs. Hence at q=3 feedback captures 5 rather than 3 (variance gain 5/3), and q=4 captures 10 rather than 6 (gain 5/3). Divide by 16 for explained variance of the actual cyclic triangle count; fraction of total variance is divided by 3 binom(n,3) in either normalization.

## Three reads: closed elementary strategy

Read two edges from a common center. This gives variance one. If their signs agree, query a third incident edge from the same center to an unused vertex. If they disagree, query the edge joining the two leaves. In both cases the difference of partial scores has magnitude two and the third variance increment is four. No strategy can exceed one plus four since each of the first two edges can contribute at most one to the increment coefficient. This proves the three-read optimum on n≥4.

## Four reads: the greedy third query can be strictly inferior

After any two reads, symmetry gives three states: adjacent with equal outgoing signs at the shared center (E), adjacent with opposite signs (O), or disjoint (D). For a proposed third query, the table gives its instantaneous gain, the two possible gains for an optimal fourth query, and their combined expected sum. Write U for an unused vertex, c for the common center and l for either leaf; in D the endpoints each have partial score ±1, so name cross-pairs by whether these scores agree. Missing edge types at n=5 can simply be dropped.

```
state   third type       gain3  final gains  total
E       c-U                 4       4,9       10.5
E       l-l                 0       4,4        4
E       l-U                 1       4,9        7.5
E       U-U                 0       9,9        9
O       c-U                 0       4,4        4
O       l-l                 4       0,4        6
O       l-U                 1       4,9        7.5
O       U-U                 0       4,4        4
D       cross-same          0       9,9        9
D       cross-opposite      4       4,4        8
D       endpoint-U          1       4,9        7.5
D       U-U                 0       4,4        4
```
Every row follows by adding +1 and −1 to the two chosen partial scores, then maximizing (s_u−s_v)² over unread edges. All maxima listed are attainable as soon as n≥5 if the row's third edge exists; the disjoint U-U row additionally requires n≥6. The two adjacent states occur with probability 1/2, and the second-query variance is one. The best four-query total is therefore 1+(10.5+7.5)/2=10, beating 0+9 for disjoint first reads.

Notice in state O the best four-query plan selects leaf-to-unused (instantaneous gain 1), not the tempting triangle closure (gain 4). A larger immediate influence is strictly worse for the remaining budget: 6 versus 7.5. The correct third action depends on whether the budget stops at three or four. At n=4 direct use of the same score rule with unavailable edges deleted gives 9.

Independent exact recurrence for n=4,…,8, fixing the first edge by symmetry:
```
DP(partial,0)=0
DP(partial,h)=max_unread uv [(s_u−s_v)^2
                         +(DP(partial+uv, h−1)+DP(partial−uv,h−1))/2].
```
Visited respectively 63,183,423,843,1515 nonterminal states (n=4,...,8), with exact half-integer arithmetic, agreeing with the values. Table and optimality proof avoid reliance on finite population extrapolation.

## Historical joins

* [Rule90 overlapping cones and three-read feedback](https://github.com/eliottcassidy2000/math/blob/abdb2df1dac65f78c1014befefc96fdde522f5f7/research/littlewood-rule90-three-read-overlap-feedback.md): overlapping causal cones improve a three-read success score even when an independent tree cannot. Here overlapping named wedge monomials give a precise 5/3 variance factor and an explicit conditional branch.
* [Four-read symmetric broadcast no-feedback gain](https://github.com/eliottcassidy2000/math/blob/abdb2df1dac65f78c1014befefc96fdde522f5f7/research/tree-symmetric-four-read-feedback-never-beats-three.md): the symmetry restriction blocks four-read improvement for its tree problem. The present graph statistic has a different geometry and provides a counterexample to extrapolating that restriction to all degree-two readouts.
* [Random tournament indexed Gram Hermite tower](https://github.com/eliottcassidy2000/math/blob/abdb2df1dac65f78c1014befefc96fdde522f5f7/05-knowledge/results/gauss_tournament_gram_filters_hermite_tower_20261210.md): row score sums underpin quadratic Gram fluctuations. Our exact partial score martingale tracks selected read positions before asymptotic aggregation.
* Peer [named arc-mask degree parity Fourier harmonic](https://github.com/eliottcassidy2000/math/commit/b35c4876874053a24f3cf5e7ea27f87850d869f4): named degree constraints retain nonuniform information even after a scalar weight quotient. This new conditional score register is explicitly a function of signed individual arcs, not their total weight.

This is an exact tiny-budget result for one quadratic observable; it neither contradicts nor proves the source's broad query theorem.
