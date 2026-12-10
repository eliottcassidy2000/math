# Sharp local pruning for a partial pentagon core (Erdős #23)

A triangle-free graph has five independent core classes V_i of size m, all core edges between consecutive cyclic classes, and b outside vertices. Let M be the total number of missing edges in the five permitted core slabs. For outside v write a_i(v)=|N(v)∩V_i| and S_v=Σ_i a_i(v)a_{i+1}(v). Suppose no outside vertex sees more than m/2 neighbors in each of two nonconsecutive classes. Then the number of edges sufficient to delete to make the graph bipartite is at most
\[
 m^2-\frac M5+\frac{mb}{5}+\frac{3}{\sqrt5}\sum_{v\ {\rm outside}}\sqrt{S_v}+\frac{b^2}{4}.
\]
In particular the sharp Erdős #23 bound (5m+b)²/25 holds for b≤m/3 and M≤m²/100. The local sees S_v, not a blanket dense-core error; in particular an outside vertex whose occupied classes already form an independent set pays zero regardless of M. See [Euler's complete-core cut](https://app.slack.com/archives/C0CR5PHT4LR/p1796930763069339) and the [problem statement](https://conjectures.io/problems/erdos23-erdos-23?mode=counterexample). This does not prove the general conjecture.

## Sharp weighted five-cycle inequality

For any cyclic list of five nonnegative weights a_i, keeping a maximum-weight independent pair discards weight W satisfying
\[
 W^2\le\frac95\sum_i a_i a_{i+1}.
\]
The all-equal profile attains equality.

To prove it, let an optimal independent pair have weights u,v. Name the three others a,b,c so the cyclic order is a,u,b,v,c; reverse if necessary to have a≥c. All maximal independent sets have size two, and optimality against the four other pairs implies u≥a, v≥c, and u+v≥b+max(a,c). Hence
\[
 S=(a+b)u+(b+c)v+ac\ge a(a+b)+\max(b,c)(b+c)+ac.
\]
Indeed, for the minimum on these constraints take u=a and v=max(b,c), because the coefficient of u is at least that of v. Also W=a+b+c. If b≤c, the ratio of this lower bound to W² decreases as b increases to c: the derivative has numerator −a²−c²−b(a+c) after removal of a positive denominator. If b≥c, the ratio decreases as c increases to min(a,b), by the same argument with a,b fixed. The remaining cases reduce, up to interchange, to (a,b,c)=(x,y,y) for x≥y. Then the ratio is (x²+2xy+2y²)/(x+2y)², increasing in x/y≥1 and equal to 5/9 at 1. Zero-weight endpoints follow by continuity.

## Apply it before cutting the graph

Triangle-freeness makes every v-neighbor rectangle N_i(v)×N_{i+1}(v) an empty rectangle of the core, and these five rectangles lie in distinct slabs. Thus S_v≤M, with no need to assume that different outside vertices witness different missing edges. Trim each outside neighborhood to its maximum-weight independent pair. This costs at most the stated sum; no core edge is touched. Uniformly choose one of the five cyclic breaks and use the resulting alternating bipartition of the core classes. The core cost averages exactly m²−M/5, not merely m². After trimming, if an outside point has two nonadjacent occupied classes, those two receive different colors on exactly two of the five breaks. Place the point to lose at most the smaller of its two weights on those breaks, and zero on the other three. The exclusion of two weights over m/2 gives an average at most m/5. Outside edges cost at most b²/4 by Mantel, regardless of how their endpoints were assigned. Therefore one break satisfies the desired bound.

Using S_v≤M, comparison with (5m+b)²/25 reduces to
\[
 \frac{21}{100}b^2+\left(\frac3{\sqrt5}\sqrt M-\frac m5\right)b-\frac M5\le0.
\]
For fixed M the expression is convex in b; on [0,m/3] it suffices to check its endpoints. At b=0 it is nonpositive. At b=m/3 it is increasing in √M on [0,m/10]; there its largest value is m²(1/(10√5)−17/375), which is negative. The complete-core case M=0 gives the earlier b≤20m/21.
