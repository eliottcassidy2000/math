# Exact erasure cost for a signless comparison graph

The [surplus-read precision criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/285111dc14e0b8a481391dd2948476485356a249/sources/project11-signless-surplus-reads-two-threshold-precision.md) is a linear-time test for a fixed surviving bank: a precision-H connected component needs a pin or a deeper odd cycle. Optimizing the physical set of reads to erase is different. The exact weighted price is a three-state graph problem, and with a free connected lower bank it recovers weighted MaxCut literally.

Let y_v be the scaled variables, known in advance to be divisible by π^(b_v). A pair row measures y_u+y_v at effective precision h_e (subtract the row-factor valuation from its physical precision); a singleton measures y_v at effective precision h_v. Allow row deletions with nonnegative weights, and take immutable prior pins b_v with infinite deletion cost. To hide a digit of y_i modulo π^H, H≥1, compare two completions and let r=v(2). The exact minimum erasure cost is attained by differences
```
y_v = π^(H−1) s_v,      s_v ∈ {0,+1,−1},      s_i≠0.
```
The objective charges each physical row once, according to:
* a singleton at precision ≥H is charged if its vertex is nonzero;
* a pair at precision ≥H is charged if just one endpoint is nonzero;
* a pair at precision ≥H+r is charged if both endpoints have the same nonzero sign.

For r=0 the two pair conditions live at the same threshold. In equal characteristic two use r=∞: the equal-sign condition vanishes. To read an original vertex coefficient x_i modulo π^s, set H=b_i+s after scaling, with a common shift if needed to make the b's nonnegative.

## Why three levels suffice

Every stated labeling gives a genuine integral difference (provided it avoids deleting prior pins), and the objective is precisely the cost of the rows where it is visible. Conversely consider any deletion set that hides a difference. In the surviving graph of rows read at ≥H, take the component C of i. It has no surviving pin at ≥H and its stronger-edge subgraph at ≥H+r is bipartite: otherwise following an odd cycle of strong congruences would force 2y_v divisible by π^(H+r), then propagation along the shallower edges would force π^H|y_i. Color each connected component of the stronger-edge subgraph inside C with opposite signs across its edges, use those signs on C, and use zero outside C. All surviving high constraints still vanish. Shallower rows cannot see the witness, and rows in [H,H+r) cannot see the sums of two nonzero signs in C. Thus one of the three-state witnesses uses only deletions already paid for. This proves equality, including heterogeneous depths, pins and physical prices.

## A MaxCut subcase

Over Z_2 take H=1. Join all variable vertices to a new center with immutable pair reads at depth one. These shallow rows enforce full nonzero support in any hiding witness for the center, but impose no sign condition on it. Give every edge of an arbitrary weighted graph on the variable vertices a deletable read at depth two. The cost is exactly the weight of the edges *not* crossing the sign partition. Minimizing it is total edge weight minus the maximum cut weight. Thus the fixed-bank test and the cheapest erasure problem cannot be conflated: already this two-depth case contains weighted MaxCut. For example a depth-two unit triangle with the shallow star needs one deletion, and the next shallow digit would erroneously price the edges incident to the center.

The [marked Gram identity](https://github.com/eliottcassidy2000/abstract-structures/blob/92a6a093bcc36ba5335fa2249dfd36941395f580/abstract-concepts/marked-gram-newton-polygon-and-smith-loss.md) retains all marked minors but does not optimize which rows disappear. The [Petersen marked operator card](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/abstract-concepts/petersen-pentagon-pollock-smooth-lifts-and-rule90.md) makes an analogous separation between legal marked edge changes and cheaper quotient moves. Here the sign partition is mathematical evidence for the exact physical price; the result still assumes the supplied signless chart and does not construct the frame from the Lean release.

## Exact replay over small quotient rings

```js
function price(n,p,edges,pins,i,H,ternary){
 const M=ternary?3:p**3, pi=p**(H-1), mod=p**H;
 let best=Infinity;
 for(let X=0;X<M**n;X++){
   let x=Array.from({length:n},(_,j)=>Math.floor(X/M**j)%M);
   if(ternary)x=x.map(v=>v===2?-pi:v*pi);
   if(x[i]%mod===0)continue;
   let cost=0;for(let [v,h,w] of pins)if(x[v]%p**h)cost+=w;
   for(let [v,u,h,w] of edges)if((x[v]+x[u])%p**h)cost+=w;
   best=Math.min(best,cost);
 }
 return best;
}
let seed=385,rand=(n)=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>14)%n,checks=0;
for(let p of [2,3])for(let k=0;k<96;k++){
 let n=2+rand(2),pins=Array.from({length:n},(_,i)=>[i,rand(4),1+rand(8)]),edges=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){let h=rand(4);if(h)edges.push([a,b,h,1+rand(8)])}
 for(let i=0;i<n;i++)for(let H of [1,2,3]){
   if(price(n,p,edges,pins,i,H,true)!==price(n,p,edges,pins,i,H,false))throw Error([p,k,edges,pins,i,H]);
   checks++;
 }
}
console.log(checks); // 1413
```
