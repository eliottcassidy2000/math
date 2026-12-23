# Note 214: exact mixed binary/ternary list budget for distinct outgoing tournament scores

2026-12-23. [Source note 000214](https://github.com/anthropics/crypto-notes/tree/main/notes/000214-list-1-2-3-conjecture). Read README, forms (refined splitting and counting), twice (Hall/token count), why and proof (contiguity, Laurent residue, shifted Euler operators, one-flat route, common denominator cancellation, protected row), geometric proof overview, and open problems. The applications section was sampled, not audited in full, and no Lean build rerun. The source solves undirected incident-edge list weighting via a doubled-row permanent certificate. Here the outgoing-only tournament version has disjoint variable groups and its exact mixed-list reserve can be computed, not just bounded.

## Statement

Fix a labelled tournament on n vertices, with sorted outdegrees d_0 <= ... <= d_(n-1). Assign each oriented arc a real weight from a specified list of size two; we may designate some arc positions to have lists of size three instead. The positions of the upgrades are chosen before the list contents are revealed. Weighted outgoing scores must be pairwise distinct. The exact minimal number of upgraded arcs guaranteeing such a choice for every possible collection of lists is

    B(T) = sum_{i=0}^{n-1} max(0,i-d_i).

No pins or unknown changes to the orientation are assumed. The assertion is for arbitrary real two- and three-element sets, not necessarily positive integer sets, and counts the extra list entries at named physical arcs.

Proof: the outgoing arcs of different vertices are disjoint. If a vertex with outdegree d has r upgraded arcs, its set of possible sums has at least 1+d+r elements. This follows by repeated addition of finite sets of real numbers, using |X+Y|>=|X|+|Y|-1; a monotone path through the sorted sums supplies the bound. The same is true if a fixed initial offset is added at the vertex. If these lower bounds, sorted, are at least 1,2,...,n, choose distinct sums greedily, then realize them on the disjoint outgoing variable groups. Conversely the lists {0,1} and {0,1,2} give exactly the nested sets [0,d+r], so that this capacity condition is necessary to guarantee all collections of lists (zero initial offsets suffice for this lower bound).

The condition is equivalent to assigning ranks 0,...,n-1 to the vertices with rank <=d+r. A given assigned rank t costs max(0,t-d) upgrades, subject to t<=2d. If a smaller outdegree d is assigned a larger rank t than another outdegree d', swap them: both ranks remain feasible and the sum of the positive-part costs cannot increase. Indeed the increase in (x-d)_+ between two fixed x values decreases with d. Thus a minimum is attained by assigning rank i to the ith sorted degree. Feasibility follows from the tournament inequality sum of the first i+1 degrees >=i(i+1)/2, hence d_i>=ceil(i/2). The displayed formula results. It is exact even if the upgrade locations themselves may be chosen after seeing the adverse common lists, because the capacity lower bound uses identical nested lists regardless of placement.

## Sharp extremum across all tournaments

Put m=floor((n-1)/2). Then max_T B(T)=m(m+1)/2.

Let delta_i=i-d_i. The sum is zero, delta_0<=0, delta_(n-1)>=0, and delta_(i+1)<=delta_i+1. In a positive run of length a, the positive values are bounded by 1,2,...,a, since it starts immediately after a nonpositive integer. Analogously a negative run of length b has absolute values bounded in reverse by 1,2,...,b. If P positive and Q negative entries occur, the positive mass (which equals the negative absolute mass) is at most both P(P+1)/2 and Q(Q+1)/2, by superadditivity of triangular numbers when runs are combined. Unless all deltas are zero, there is at least one zero: a negative-to-positive transition cannot jump over zero, including the endpoint cases. Hence min(P,Q)<=m and the result follows.

For odd n=2m+1, the regular tournament has d_i=m, attaining the bound and is the unique extremal score sequence: equality forces a single positive and negative run of length m, both ramping at unit increments toward/away from the single zero. For even n=2m+2, take a regular (2m+1)-tournament and adjoin a source or a sink; the degree shift preserves the triangular positive mass. Many further even extremal score sequences exist.

Examples: n=5 needs at most 3 promoted arcs, n=7 at most 6, n=27 at most 91, n=125 at most 1953. Thus the odd-rung extremal regular score plateaus use the same triangular numbers as several independent tournament phase budgets, but the present object is distinct-score realization, not computation of tournament isomorphism classes.

## Exhaustive check and replay

Landau score sequence enumeration on n=2..14: 228,599 sequences; extremum matches formula at each n. Independent minimum-cost rank matching for all 97 score sequences on n=2..7 also agrees.
```js
let counts=0,small=0;for(let n=2;n<=14;n++){let target=n*(n-1)/2,best=-1,num=0;function rec(a,sum){let k=a.length;if(k===n){if(sum!==target)return;num++;let c=a.reduce((v,d,i)=>v+Math.max(0,i-d),0);best=Math.max(best,c);if(n<=7){let found=Infinity;function p(i,used,cost){if(cost>=found)return;if(i===n){found=cost;return}for(let e=0;e<n;e++)if(!(used>>e&1)&&e<=2*a[i])p(i+1,used|(1<<e),cost+Math.max(0,e-a[i]))}p(0,0,0);if(found!==c)throw Error("matching");small++}return}for(let x=a.at(-1)||0;x<n;x++){let s=sum+x;if(s<(k+1)*k/2||s+(n-k-1)*x>target||s+(n-k-1)*(n-1)<target)continue;rec([...a,x],s)}}rec([],0);let m=Math.floor((n-1)/2);if(best!==m*(m+1)/2)throw Error("extremum");counts+=num}console.log({counts,small})
```

## Crosswalk

* [S95 Cartan commutator](https://github.com/eliottcassidy2000/math/commit/3174cfb2ef0c811198eff835ef85134dc6a0ceb1): regular tournaments are the commuting Cartan sectors; here for every odd order regular degree plateaus are uniquely maximally expensive in the weighted output-score list model.
* [S202 Landau/permutohedron merger](https://github.com/eliottcassidy2000/math/commit/72d1d8dd7075da097c53ddac812f1ed423956242): the score lattice becomes an assignment capacity condition, with staircase height measured by positive deficit.
* [S307 Smith metagraph](https://github.com/eliottcassidy2000/math/commit/35900f5184070c671727ac058aaa8a5d20d82f02): resistance and score-axis concordance is a different weighting scheme; our triangular cost separates the score axis from all within-score adjacency.
* Riemann's 209 regular-score subcube maximizes free cycle moves while scores are held fixed; the same regularity maximizes this reserve required to separate the weighted outgoing scores. Hadamard's K4 218 cover obstruction concerned overlapping equations; outgoing weights avoid this specific issue by disjoint variable sets. These are finite exact statements, not a solution of unrestricted directed/undirected irregularity strength.
