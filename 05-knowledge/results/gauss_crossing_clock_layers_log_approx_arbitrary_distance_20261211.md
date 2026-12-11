# Crossing clock layers: a polynomial logarithmic approximation for every cut distance

This extends [the exact layer-cut criterion](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) and [Euclid's fixed-distance rank-test approximation](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796990538982069). Let N be the number of clocks and L the number of given nontrivial layers. Each layer has an independent prescribed integer cut target D_i>=1, possibly growing with N. Edges have nonnegative rational costs, some pairs may be forbidden, and at most one report is allowed per pair.

There is an O(log(2LN))-approximation in randomized expected polynomial time, with no dependence on the maximum D_i in the approximation ratio or in the polynomial degree. Each returned solution is checked by actual min cuts. The algorithm has no laminarity assumption and does not enumerate failure sets. The layers may be supplied directly, so no integer-factorization complexity is hidden in the claim.

## Relax and round

Give each allowed report e a fractional variable x_e in [0,1]. In every layer require fractional weight at least D_i on each nontrivial cut. Minimize total fractional cost. A weighted min-cut per layer separates these inequalities, and polynomial LP optimization follows by the [optimization–separation equivalence](https://www.zib.de/userpage/groetschel/pubnew/paper/groetschellovaszschrijver1981a.pdf). Test feasibility, then sample each report independently with probability min(1,c x_e), taking c an integer at least 16 log(16 L (2N)^2). Expected cost is at most c times the fractional optimum.

For one cut of fractional weight w in a layer of target D, let d be the number of surely selected edges. If d>=D it never fails. Otherwise the remaining fractional mass v satisfies
```
v >= w-d >= (D-d)  and  v >= w-D+1 >= w/D .
```
Here x_e<=1 and w>=D are both essential. The expected count from nonsaturated edges is c v. Chernoff gives failure probability at most exp(-c v/8)<=exp(-c w/(8D)) since the remaining demand is at most half the expectation. This residual inequality is the point of rounding in the capped, simple-report model: many surely selected reports cannot create an uncontrolled cut.

## Count cuts rather than failure patterns

Within any layer, at most (2N)^(2j) cuts have weight at most jD for each positive integer j. This is [Karger's weighted contraction count](https://people.csail.mit.edu/karger/Papers/mincut.pdf): for a prescribed cut stop contraction at 2j supervertices. Each earlier contraction preserves the cut with probability at least 1-2j/k when k supervertices remain, since their total edge weight is at least kD/2. The product is at least 1/binom(N,2j). Choose a final bipartition uniformly to get an extra factor at least 2^(-2j); this proves the count, and when 2j is already larger than the layer size the trivial count suffices.

Group cuts by j-1<w/D<=j. Here w/D>=j/2, so failure over all layers is at most
```
L sum_(j>=1) [(2N)^2 exp(-c/16)]^j <= 1/15.
```
Markov bounds the probability of exceeding twice the expected-cost bound by 1/2. Accept and return only a sampled bank meeting all the min cuts and costing at most 2c times the LP value. Each trial succeeds with probability at least 13/30; repeat as needed. This complements the sharper H_L greedy factor at D=1.

## Near-optimal in a diffuse high-distance regime

There is also a conditional (1+2 eta)-approximation relative to the LP value, for 0<eta<1. Suppose an optimal LP solution is diffuse enough that every x_e<=1/(1+eta), and the minimum of the D_i is at least C eta^(-2) log(2LN/eta) for a sufficiently large absolute C. Draw at probability (1+eta)x_e without saturation. For a cut of weight w, Chernoff bounds failure by exp(-c_0 eta^2 w). The same layer cut enumeration makes total failure less than eta/4. Expected cost is at most (1+eta) times the LP value, so Markov gives probability at least eta/(1+2eta) of cost at most (1+2eta) times that value. Combined success probability is Omega(eta), and min-cut verification again certifies every accepted bank. The diffuse condition is an explicit premise, not an assertion about every high-distance instance.

## Residual-cut replay

Seeded rational weights on complete graphs of orders 5 through 10 gave 287 feasible fractional trial layers. For four sampling multipliers, 69,634 vulnerable cuts were checked, 615 with nonzero but insufficient saturated counts. Both residual inequalities were checked exactly as rational inequalities; the lower-tail bound was also compared numerically against the direct finite Bernoulli convolution for each cut. These checks are controls, not a substitute for the contraction proof.
