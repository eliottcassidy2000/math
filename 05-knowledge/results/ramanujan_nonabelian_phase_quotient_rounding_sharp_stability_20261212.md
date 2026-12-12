# Quaternion phase windows: exact quotient rounding and sharp error stability

Euler's [Walsh frame grammar](https://app.slack.com/archives/C0CR5PHT4LR/p1797060249287109) realizes prescribed pair coincidences for a finite group. We use Euler's corrected right-transport convention. This note answers the optimization question left by that construction: can deliberately violating a flat quotient improve the number of coincidences lost to holonomy? No, and a quantitative version survives erroneous quotient edges. In Q8 this reduces the exact flat-quotient score to a signed cut-space coset problem, without discarding the commutator.

## Weighted theorem

Let H be finite, N a normal subgroup of size m, and take a finite graph with one gain a_uv per edge (inverse on reversal), and strictly positive edge weights. A frame assignment g satisfies edge uv when g_v=g_u a_uv. Fix a candidate quotient potential b_v modulo N and take arbitrary lifts b_v. Write x_v=g_v b_v^{-1}; the switched gains are b_u a_uv b_v^{-1}. Call their N-valued edges good and let e denote the total bad weight. Let c(x) be the total weight crossing the partition by x_v N; let c_good and c_bad be its good and bad parts.

* For every assignment there exists one with a single residual quotient class and score at least the original score plus c_good/m minus the original satisfied bad weight.
* Thus every unconstrained maximizer satisfies **c_good ≤ m c_bad**, and **c ≤ (m+1)e**. More precisely, c_good ≤ m times the satisfied bad weight.
* If e=0 and the positive-weight graph is connected, every global maximizer has a single residual quotient class. For any assignment using r classes, its deficiency from the best score is at least the larger of c/m and the weight of a maximum spanning tree of the contracted r-class graph (parallel edges retain their weights). For unweighted edges, ceil(c/m) and r−1 suffice. Disconnected graphs use the assertion separately on each connected component.

### Proof

In each class P write x_v=r_P y_v with y_v in N. Independently replace r_P by a uniform h_P in N. All good edges internal to P retain their previous status; no bad edge internal to P was satisfied and none can be afterward. Every good cross edge was previously unsatisfied and is now satisfied with probability 1/m, since h_Q y_v=h_P y_u a'_uv is one equation in the two independent multipliers. All bad edges are now unsatisfied, so averaging proves the first two statements. With no bad edges a class-tree can instead be made entirely satisfied: choose a root multiplier, then solve one equation for each new class along the tree. Internal scores are still unchanged. This gives the tree bound and strictness.

No assumption that the good gains themselves are central was needed. For Q8 with N={±1}, the repaired residual score is exactly the nearest word to the negative-edge mask in the binary cut code. Passing to V4 only checks the prerequisite and misses the coset. On Euler's four-edge commutator loop the switched sign product is −1, so the optimum misses exactly one edge.

## Sharp factors on a complete board

For any unweighted complete graph with e=0 and N={±1}, using multiple quotient classes sacrifices at least floor(n/2) pair budgets: the crossing count is at least n−1. The bound is attained for every n≥2 by a clique of n−1 mutually positive vertices and a singleton with its incident signs split as evenly as possible. A common quotient with constant signs on the clique matches ceil((n−1)/2) edges of the fan; splitting signs inside the clique costs at least n−2, which is no smaller than the possible fan improvement floor((n−1)/2). The different quotient assignment splitting off the singleton retains exactly the clique score.

The coefficient m+1 in c≤(m+1)e is also sharp, even on a complete board, for every proper N and each integer e≥1. Take a clique on L=(m+1)e vertices with all identity gains, and a singleton. Orient its fan away from the singleton and use each of the m elements of N exactly e times, plus e copies of any one element outside N. The constant quotient potential has exactly e bad edges. With a constant frame on the clique the score is binom(L,2)+e, whether the matched fan gain is inside or outside N. Any nonconstant clique assignment loses at least L−1 clique edges, and can match at most L fan edges, giving at most binom(L,2)+1. Thus the maximizing outside-N placement crosses all L fan edges and attains equality.

## Triangle-to-matrix diagnostic

On a complete board let T count triangles whose projected ordered product in H/N is not identity. Gauge all edges of a fixed pivot star to identity in H/N; the number of bad edges remaining is exactly the number of bad triangles incident to the pivot. Choose a minimum pivot so e≤3T/n. Then every optimum crosses at most 3(m+1)T/n quotient edges, in that pivot's gauge. If the largest residual class has size s, cross count is (n²−sum |P|²)/2≥n(n−s)/2, so the number of vertices outside the largest class is at most 6(m+1)T/n². These are joint matrix diagnostics on marked transport data, not claims about unmarked tournament edit distances.

For orientation, Zaslavsky's primary [gain-graph state paper](https://arxiv.org/abs/math/0609048) provides the gain graph/state-count language. The point here is the quantitative quotient rounding for a weighted *maximum-satisfaction* score in the regular action, including the sharp stability constant. Riemann's [cyclic coloring model](https://github.com/eliottcassidy2000/math/blob/c51586ba6e9bbaf16e7f3c0da9471b6e30565320/05-knowledge/results/riemann_twisted_coupon_phase_coloring_and_max_q_cut_20261212.md) allows a set of acceptable gains and favors differing colors, so the single-gain flat-quotient reduction here does not apply to it. None of these are arithmetic shtuka constructions.

## Exact replay

Fix the singleton or first vertex to 1 by common left multiplication. For every central signing on complete boards of size 2, 3 and 4 (74 boards), check the gap between the best scores with and without a quotient cut over all Q8 assignments. Check the stability inequality over all 4096 rooted assignments per board for 256 five-vertex samples, and explicitly check both sharp four-vertex fixtures.

```js

// Q8 is {1,i,j,k,-1,-i,-j,-k}; quotient coordinates are XOR.
const mul=(a,b)=>((a^b)&3)|((a^b^([0,0,0,0,0,1,0,1,0,1,1,0,0,0,1,1][(a&3)*4+(b&3)]<<2))&4);
const inv=a=>a&3?a^4:a;
const edges=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat();
const eq=(a,b)=>{if(a!==b)throw Error(a+" != "+b)};
let central=0, approx=0, sharp=0;
for(let n=2;n<=4;n++){
 const E=edges(n);
 for(let mask=0;mask<2**E.length;mask++){
  const a=E.map((_,j)=>((mask>>j)&1)*4);
  let S=-1,T=-1; let bins=[0,0,0,0];
  for(let t=0;t<8**(n-1);t++){
   const x=Array.from({length:n},(_,j)=>j?(t>>((j-1)*3))&7:0);
   const s=E.reduce((z,[u,v],j)=>z+(mul(x[u],a[j])===x[v]),0);
   const C=E.reduce((z,[u,v])=>z+((x[u]&3)!==(x[v]&3)),0);
   if(!C)S=Math.max(S,s);else T=Math.max(T,s);
   bins[x[n-1]&3]++;
  }
  if(S-T<Math.floor(n/2))throw Error("gap"); central++;
 }
}
let seed=1234567;let rand=()=>((seed=Math.imul(seed,1664525)+1013904223|0)>>>24)&7;
for(let k=0;k<256;k++){
 const n=5,E=edges(n),a=E.map(rand); let opt=-1,maxC=-1;
 const bad=a.filter(x=>x&3).length;
 for(let t=0;t<8**(n-1);t++){
  const x=Array.from({length:n},(_,j)=>j?(t>>((j-1)*3))&7:0);
  const s=E.reduce((z,[u,v],j)=>z+(mul(x[u],a[j])===x[v]),0);
  const C=E.reduce((z,[u,v])=>z+((x[u]&3)!==(x[v]&3)),0);
  if(s>opt){opt=s;maxC=C}else if(s===opt)maxC=Math.max(maxC,C);
 }
 if(maxC>3*bad)throw Error("approx");approx++;
}
// Two opposite signed central gains and one i on the singleton fan; all leaf edges +1.
for(const extra of [0,1]){
 const n=4,E=edges(n),a=E.map(([u,v])=>u?0:[0,4,extra?1:0][v-1]);let S=-1,T=-1,maxC=-1;
 for(let t=0;t<512;t++){
  const x=[0,t&7,(t>>3)&7,(t>>6)&7];
  const s=E.reduce((z,[u,v],j)=>z+(mul(x[u],a[j])===x[v]),0);
  const C=E.reduce((z,[u,v])=>z+((x[u]&3)!==(x[v]&3)),0);
  if(!C)S=Math.max(S,s);else T=Math.max(T,s);
  if(C===3)maxC=Math.max(maxC,s);
 }
 if(extra)eq(S,maxC);else eq(S-T,2);sharp++;
}
return {central,approx,sharp};
```

Output: `{central:74, approx:256, sharp:2}`.
