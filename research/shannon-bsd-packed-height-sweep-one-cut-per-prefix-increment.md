# The entire convex packed height sweep runs on the original comparison graph

[Neményi's interlacing theorem](https://github.com/eliottcassidy2000/math/blob/04ac5bc2c37512f99d0a1575e97f89fbff5f29a0/research/nemenyi-bsd-packed-prefix-interlacing-and-height-sweep.md) and [the convex-tension circulation certificate](https://github.com/eliottcassidy2000/math/blob/fab5dbefa6b000746696259f39a98bec0da58f77/research/shannon-bsd-packed-convex-tension-circulation-certificate.md) combine to eliminate even the extended threshold graph when calculating all cardinalities. This is the finite ordinary packed model, not the manuscript's source transfer.

Let U_0=0, U_i−U_(i−1) in {0,1}, and let E(U)=sum_e phi_e(U_j−U_i) over named forward interval edges e=(i,j), where phi_e is any discrete convex function on the permitted integer tension interval [l_e,r_e]. Assume the specified interval constraints are feasible at the cardinalities being compared; the unconstrained spine gives k=0,...,n. Linear spin fields are allowed. Denote by Y^k the coordinatewise least minimizing cumulative path with U_n=k.

**Theorem.** Given Y^k, compute Y^(k+1) by one binary s-t min-cut on the **original n+1 cumulative vertices**, with O(n²) possible pair edges. Therefore the entire height sweep takes at most n such binary cuts, not n separate extended threshold networks on O(n²) vertices each. All switching prices, optimum values and least prefix paths are recovered. The method also works with arbitrary discrete convex interval costs and arbitrary pinned tension constraints, starting at the least feasible cardinality and its least optimizer.

## General convex interlacing

Neményi's proof for squares extends to every convex difference cost. Indeed phi(y−x) is submodular in the two endpoint labels. Taking pointwise min and max of two prefix paths preserves the permitted inequalities l_e<=U_j−U_i<=r_e (difference inequalities are closed under both min and max). It does not increase the sum of energies. Thus at fixed cardinality, minimizers are closed under min and max, giving a unique least path.

For consecutive k,k+1, use min/max on Y^k and Y^(k+1), whose terminal cardinalities are preserved. Both must remain optimal, giving Y^k<=Y^(k+1). Next use min/max on Y^k+1 (add one to every coordinate, including index zero) and Y^(k+1). The max starts at 1 and ends at k+1; subtracting 1 recovers a path at k. The min starts at 0 and ends at k+1. Translation leaves every edge tension and energy unchanged. Feasibility and optimality are again preserved, and minimality at k+1 gives Y^(k+1)<=Y^k+1. The proof also holds under specified interval bounds. The feasible terminal k form an integer interval: take two feasible paths at k1<k2, and take pointwise min of the larger with a suitable positive translate of the smaller, producing any intermediate k while preserving all difference inequalities. No skip is hidden in the sweep.

For arbitrary discrete convex costs, midpoint rounding of optimum paths at k-1,k+1 still gives paths at k: floor and ceiling of the coordinatewise mean preserve integer difference bounds. Each interval's two rounded tensions sum to the previous two and differ by at most one, improving their combined convex cost. Hence the optimum value sequence is convex, with strictness at a terminal interval strictly convex there. The exact switching rewards are successive differences.

## One binary cut for each increment

Starting from Y=Y^k, solve for delta_i in {0,1}, delta_0=0, delta_n=1. The candidate next path is Y+delta. Interlacing guarantees that the true least next optimizer occurs among these binary shifts.

For edge e=(i,j) at tension d=Y_j−Y_i, its new cost is the binary function
    F_e(delta_i,delta_j)=phi_e(d+delta_j−delta_i).
The four entries are
    F(0,0)=F(1,1)=phi(d),
    F(0,1)=phi(d+1), F(1,0)=phi(d−1).
The submodular inequality 2 phi(d)<=phi(d−1)+phi(d+1) is exactly discrete convexity. Thus when both neighboring tensions are allowed this is a single ordinary binary cut edge with weight [phi(d+1)+phi(d−1)−2phi(d)]/2 and the associated unary terms. At the lower tension bound, forbid (delta_i,delta_j)=(1,0) by a hard implication i->j; at the upper bound forbid (0,1) by j->i. For a missing neighboring cost, extend by an arbitrary locally convex slope before adding the hard implication; the forbidden value is irrelevant. When both bounds coincide impose equality. Fix delta_0=0, delta_n=1 by terminal arcs.

Consequently the optimization of this one-unit **cumulative shift** is a min-cut on the original vertices (not on the original spins). The coordinatewise least minimum shift is obtained by taking the source-reachable minimum cut in a max-flow residual graph, using delta=1 on the source side. It agrees with the global least next optimizer because that optimizer is among the shifts, and the feasible minimizers form a min-closed family. Initialize at Y^0=0 if all spine words are feasible; otherwise solve once for the least feasible cardinality. Repeating gives the claimed full sweep.

In particular the raw high positions do not form a nested greedy chain, but their cumulative paths form a sequence of adjacent binary lifts. This is a genuinely smaller comparison object at each stage than the earlier general threshold graph.

## Replay

The following exhaustive test uses arbitrary randomly generated convex interval costs, not just quadratics. Every one-unit shift was enumerated and compared to the full optimum list, including the pointwise least optimizer, in 2,700 stage checks.

```js
let seed=1581,rnd=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%n;let tests=0;
for(let n=2;n<=10;n++)for(let z=0;z<50;z++){
 let F=[];for(let i=0;i<n;i++)for(let j=i+1;j<=n;j++){let slope=rnd(19)-9;let a=[0];for(let k=1;k<=j-i;k++){slope+=rnd(5);a.push(a.at(-1)+slope)}F.push([i,j,a])}
 function cost(U){return F.reduce((s,[i,j,a])=>s+a[U[j]-U[i]],0)}
 function valid(U){return U[0]===0&&U.slice(1).every((x,i)=>x-U[i]===0||x-U[i]===1)}
 let best=Array(n+1).fill(Infinity),Y=Array(n+1).fill(null);
 for(let m=0;m<1<<n;m++){let U=[0];for(let i=0;i<n;i++)U.push(U.at(-1)+(m>>i&1));let k=U[n],v=cost(U);if(v<best[k]){best[k]=v;Y[k]=U}else if(v===best[k])Y[k]=Y[k].map((x,i)=>Math.min(x,U[i]))}
 let U=Array(n+1).fill(0);for(let k=0;k<n;k++){let opt=Infinity,Z=null;for(let m=0;m<1<<(n-1);m++){let V=U.map((x,i)=>x+(i===0?0:i===n?1:(m>>(i-1)&1)));if(!valid(V))continue;let v=cost(V);if(v<opt){opt=v;Z=V}else if(v===opt)Z=Z.map((x,i)=>Math.min(x,V[i]))}if(opt!==best[k+1]||Z.join()!==Y[k+1].join())throw Error("sweep");U=Z;tests++}
}if(tests!==2700)throw Error("coverage");
```

Archive links: [collatz mechanical cylinder capacities](https://github.com/eliottcassidy2000/math/blob/d90339b608ab80b357a72cd779056c63fe4d338b/research/collatz-mechanical-cylinder-capacity-lift-fence.md) retain a marked cumulative address rather than individual phase counts; [residue-tree greedy increments](https://github.com/eliottcassidy2000/abstract-structures/blob/09e47ed9eaa911a897121699d2829d7c212e8e50/abstract-concepts/residue-chart-greedy-flow-hypergraph-transition.md) give true nested subsets in one hierarchy, whereas here only the prefix paths nest; [prime-ending flow](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e) gives the shared comparison graph used by every marginal flow. This is a new exact optimization procedure for the same global relational data, not an inference that the ordinary model is the manuscript's mixed source.
