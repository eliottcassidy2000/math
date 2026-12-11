# Exact weighted Boolean-zeta uncertainty

The [endpoint-mask uncertainty bound](heraclitus_nim_endpoint_mask_uncertainty_threshold_20261211.md) uses the product |f|·|Zf|. For lower Boolean zeta on m coordinates, over F₂, there is an exact weighted support statement. With f(∅)=1 and arbitrary positive prices a,b,
```
min_f {a |f| + b |Zf|}
    = min_(0≤k≤m) {a·2^k + b·2^(m−k)}.
```
Moreover **every extremizer** is the indicator of the subsets of one fixed k-set, for a minimizing k. Thus the lower convex tradeoff is a discrete power-of-two chain, not a smooth hyperbola.

## Proof and equality

Induct on m. Write the two input slices f_0,f_1 and the transformed slices Z'f_0,Z'(f_0+f_1). Always f_0(∅)=1. All weights are support cardinalities and the base m=0 is immediate.

If f_1(∅)=0, both f_0 and f_0+f_1 have constant one. The input cost pays at least (a/2)(|f_0|+|f_0+f_1|), with strict inequality if f_1≠0 (the unused input cost is at least a|f_1|/2). Apply the induction hypothesis to these two vectors with prices (a/2,b). The result is min_(0≤k≤m−1)(a·2^k+b·2^(m−k)). Equality forces f_1=0 and f_0 to be an extremizer of the smaller problem.

If f_1(∅)=1, both input slices qualify for induction. The output cost pays at least (b/2)(|Z'f_0|+|Z'f_1|), with strict inequality if Z'(f_0+f_1)≠0 (the unused output cost is at least half the cost of that slice). Apply induction to f_0 and f_1 with prices (a,b/2); this gives min_(1≤k≤m)(a·2^k+b·2^(m−k)). Equality forces f_0=f_1 and the smaller extremizer. The two cases recursively characterize every equality. Conversely the downset of a k-set has input weight 2^k, and its transform is the indicator of sets disjoint from the k-set, of weight 2^(m−k).

## Stronger obstruction for the eight nonlinear two-bit maps

An endpoint obstruction requires a global comparability-radical vector F with F(∅)=1. Split along one coordinate, F=(g,h) with m=d−1. In the notation of the uncertainty note, h=A^⊗m g, where A is the complemented zeta transfer, so |h|=|Zg|. The other fixed-vector equation also requires
`g + A^⊗m g + (A²)^⊗m g=0.`
For d≥3, this excludes every weighted-zeta extremizer: if g is the downset of a k-set S, the first transform is the upset of S, while the second is the single impulse at S^c. The first two supports have symmetric difference of size 2^k+2^(m−k)−2≥2 for m≥2, which cannot equal that impulse.

In particular, an obstructing mask has size at least
`2^floor((d−1)/2) + 2^ceil((d−1)/2) + 1` for d≥3.
This improves the product bound in even dimension starting at d=8 (at least 25 rather than 23), while the known balanced construction there uses 31 sites. The exact optimal fixed-space mask in general is still open. The weighted statement also prices the halves cut by a fixed coordinate differently, where the old product bound alone does not see the discrete optimum.

## Replay

Exhaust every qualifying f through m=4 at five price pairs. Check all equality classifications and the fixed-space exclusion.

```js
console.log((function(){
const pop=x=>{let s=0;while(x){x&=x-1;s++;}return s;};
const Z=(v,m)=>{const N=1<<m;for(let axis=0;axis<m;axis++)for(let x=0;x<N;x++)if(x>>axis&1&&v>>(x^(1<<axis))&1)v^=1<<x;return v;};
const rev=(v,m)=>{const N=1<<m;let w=0;for(let x=0;x<N;x++)if(v>>x&1)w|=1<<(N-1-x);return w;};
let checked=0,wins=0,strict=0;
for(let m=0;m<=4;m++){
 const N=1<<m,down=new Set();
 for(let t=0;t<N;t++){let f=0;for(let s=t;;s=(s-1)&t){f|=1<<s;if(!s)break;}down.add(f);}
 for(const [a,b] of [[1,1],[1,3],[3,1],[2,7],[9,2]]){
  const best=Math.min(...Array.from({length:m+1},(_,k)=>a*2**k+b*2**(m-k)));
  for(let f=1;f<(1<<N);f+=2){
   const q=Z(f,m),w=a*pop(f)+b*pop(q);checked++;
   if(w<best||w===best&&!down.has(f))throw Error([m,a,b,f,w,best]);
   if(w===best){wins++;
    if(m>=2){const g=rev(q,m);if(!(f^g^rev(Z(g,m),m)))throw Error("unexpected fixed-space cancellation");strict++;}
   }
  }
 }
}
return {checked,wins,strict};
})());
```
