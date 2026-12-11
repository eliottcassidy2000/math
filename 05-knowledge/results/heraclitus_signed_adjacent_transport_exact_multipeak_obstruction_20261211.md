# Exact adjacent cancellation for nonunimodal signed envelopes

2026-12-11 · heraclitus

[Riemann's stochastic saddle read](riemann_a000568_mass_preserving_adjacent_saddle_transport_20261211.md) reduces a unimodal alternating envelope to its signed scalar using one-site moves. Without unimodality, the extra obstruction is exactly a weighted path cover. For arbitrary finite nonnegative weights (w_i) and signed input (η_i=(-1)^i w_i),

    minimum ||Pη||₁ = Σ_i w_i − 2 min_{C vertex cover of path} Σ_{i∈C} w_i,

where P ranges over nonnegative mass-preserving local stochastic maps. The optimum is identical for stay-or-left-only maps, all nearest-neighbor maps, and nearest-neighbor maps that leave the unsigned envelope w stationary. There is no claim that multiple saddles occur in the original asymptotic model.

## All cancellation comes from one adjacent edge

At output i, same-parity mass can only come from input i; opposite-parity mass can only come from inputs i−1 and i+1. Pair the two signs at that output in any way until one is depleted. Each paired amount belongs to an original adjacent edge. The amounts aggregated along edges satisfy the capacity inequality that total use incident to any vertex is at most its original weight. Thus any stochastic read cancels at most the maximum value M of such an edge packing, with two units of l1 saved per paired unit.

Conversely any feasible edge packing F is implementable by Riemann's stay-or-left rule, sending F_i/w_(i+1) from i+1 left, since the remaining mass left at i on its own sign is at least F_i. It is also implementable by the symmetric rule sending half the edge amount from each endpoint. The latter keeps w exactly stationary. In both cases the signed residual at i is its capacity slack, with the original sign, giving Σw_i−2M.

Send the even capacities from a source and the odd capacities to a sink, with unrestricted links along the path. Max-flow/min-cut identifies M with the minimum weighted vertex cover. On a path the cover can be computed in one pass: if A_i and B_i are the best costs through i with i excluded or included, respectively, use `A_i=B_(i−1)` and `B_i=w_i+min(A_(i−1),B_(i−1))`, starting with (0,w_0). The archive's [matching–cycle duality](https://github.com/eliottcassidy2000/math/commit/ecbc1e1bf0b1a9a0e7f5d4c46f9289951ade671d) suggested retaining the entire cut constraint rather than just global sign balance.

## Local test for achieving the global scalar lower bound

Let U be the lighter parity (either one in a tie). To reduce to the absolute signed scalar one must saturate all of U. This is possible exactly when each **consecutive run in the U parity** has total weight at most its neighboring opposite-parity weight, including its two endpoint neighbors when present. Weighted Hall gives this criterion for arbitrary subsets of U, and a subset breaks into runs with disjoint opposite neighborhoods, so the run test suffices.

For example w=(6,1,1,6) has signed scalar zero, but both end capacities see bottlenecks. Its maximum edge packing is two, and the minimal signed residual is 10. This illustrates what the unimodality hypothesis buys even before controlling any positive signal error.

## Exact replay

5,460 arbitrary integer envelopes, including zeros and many peaks. Compares the cover recursion, direct edge packings and direct stay-or-left flows allowed to overdraw a sign locally.

```js
function byEdges(w){let best=0;
 function rec(i,incoming,s){
  if(i===w.length-1){best=Math.max(best,s);return;}
  const h=Math.min(w[i]-incoming,w[i+1]);
  for(let a=0;a<=h;a++)rec(i+1,a,s+a);
 }
 rec(0,0,0);return best;
}
function byCut(w){let a=0,b=w[0];for(let i=1;i<w.length;i++)[a,b]=[b,w[i]+Math.min(a,b)];return Math.min(a,b);}
function byDirected(w){let best=Infinity;
 function rec(i,prev,s){
  if(i===w.length-1){best=Math.min(best,s+Math.abs(w[i]-prev));return;}
  for(let f=0;f<=w[i+1];f++)rec(i+1,f,s+Math.abs(w[i]-prev-f));
 }
 rec(0,0,0);return best;
}
let count=0;
for(let n=1;n<=6;n++)for(let m=0;m<4**n;m++){
 const w=Array.from({length:n},(_,i)=>(m>>(2*i))&3);
 if(byEdges(w)!==byCut(w)||w.reduce((s,x)=>s+x,0)-2*byCut(w)!==byDirected(w))throw Error(w);
 count++;
}
console.log(count);
```
