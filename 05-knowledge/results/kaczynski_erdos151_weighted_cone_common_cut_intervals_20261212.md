# A common-cut interval is the exact weight that survives a cone seam

December 12, 2026. Extends [Gauss's subdivided-cone parity reduction](https://github.com/eliottcassidy2000/math/blob/a9a83f93edc94cc610ed197d9984825bf7df915b/05-knowledge/results/gauss_erdos151_cone_exact_one_gap_cubic_petersen_20261212.md) to arbitrary nonnegative red-edge and red-spoke prices. The new invariant says exactly when a seam still couples its endpoint marks, and how much. It applies separately to legal and exact-one palettes, whose weighted optima need not agree.

## Weighted elimination and the general two-state formula

In a cone over a subdivided path, fix an endpoint bit at each end and write x_i∈{0,1} for the red-spoke bits. Let v_i be the cost of a red interior spoke, and w_i the red base-edge cost on segment i. Set v_l=0, since the other endpoint's unary cost belongs to the source graph. The cheapest legal private edge on segment i is red exactly if its two spokes are both blue: that color is then forced, and otherwise blue is allowed and does not cost more. An exact-one palette additionally forbids two red spokes on one segment.

One can treat both cases at once by charging P for an adjacent red pair: use P=0 for the legal case, or P>sum_i (v_i+w_i) for exact-one. In the latter case there is always a valid exact-one completion for the fixed endpoints when l≥2 (take all interior spokes blue, and add the forced base edges); therefore none of the forbidden-pair penalties survives an optimum.

Switch alternate bits by y_i=x_i XOR (i mod 2). Assign the unary term of position i to the segment ending at i. In switched coordinates each row/column pair factor is a submodular matrix M_i=[a_i,b_i;c_i,d_i]. In fact on odd and even segments the matrices are, respectively,
```
 [v_i, w_i; P+v_i, 0]        [0, P+v_i; w_i, v_i].
```
Each has cross-difference −(w_i+P).

Here is the invariant for *any* sequence of real submodular 2×2 matrices, composed by minimizing over the interior bits. Put
```
 t_i = d_i−a_i,       T_i = sum_(j≤i) t_j,
 I_i = [d_i−c_i−T_i, b_i−a_i−T_i].
```
The magnitude of the final endpoint cross-difference is precisely
```
             W = length(intersection_i I_i),
```
with length zero for an empty or point intersection. This is the exact surviving comparison weight, not a bound by the worst local bottleneck.

**Proof.** For fixed first bit let D be the current difference in conditional cost between right endpoint 1 and 0. One segment sends it to
```
 min(b_i,D+d_i) − min(a_i,D+c_i)
   = clamp(D+t_i, [d_i−c_i,b_i−a_i]).
```
The identities follow by the breakpoints a_i−c_i≤b_i−d_i. In the transported coordinate D−T_i, this is projection onto I_i. If the intervals have a common point, the successive clamps compose to projection onto their intersection. If at any step the intersection becomes empty, the two clamps send the previously surviving interval to a point, so no later factor can recover an interaction. The two fixed first bits start the difference at +∞ and −∞, respectively. Their final difference is the endpoint cross-difference in absolute value, which is the surviving interval length.

For legal palettes this simplifies to explicit intervals with no matrix arithmetic. Write S_{i−1}=sum_{j<i} (−1)^j v_j. Use
```
 odd i:  [ −S_(i−1),     w_i−S_(i−1) ]
 even i: [ −w_i−S_(i−1),    −S_(i−1) ].
```
Undoing the alternating switch gives original endpoint cross-difference (−1)^(l+1) W. For all unit prices, W=1 and this recovers the parity interaction. For arbitrary weights a seam may have W=0 even when every segment individually has positive interaction.

## Exactly when the weighted source is an ordinary cut problem

Eliminate private variables along every source edge independently. The global objective is a sum of unary terms and the effective endpoint pair terms just computed. Delete every pair with W=0 as an interaction (its additive unary contributions remain). For parallel paths sum their signed cross-differences first, and discard pairs with zero aggregate. Then the reduced objective can be represented, after switching vertex bits, by an ordinary nonnegative minimum cut **if and only if** each cycle of this active signed graph has an even number of positive cross-differences.

Indeed a vertex switch reverses precisely its incident pair signs. The cycle condition is exactly the existence of switches making all pair terms submodular, by propagation along a spanning tree. They then decompose into unary prices plus nonnegative disagreement edges. Conversely, a nonnegative cut objective is submodular even if auxiliary vertices are added and minimized out: use an optimal auxiliary assignment for each of two inputs and apply the cut's meet/join inequality. If any positive pair coefficient remains, vary just its two physical vertex bits with everything else fixed; the submodular inequality fails. This proves necessity for any such cut representation of the objective, not a hardness assertion about algorithms for optimizing it.

For example, on a source cycle with one odd length-three path and other paths even, the odd path can have segment costs (1,1,1) and interior spoke costs (3,1). Its first two transported intervals are [0,1] and [2,3]. Thus the formerly frustrated odd seam is inactive and the remaining objective is an ordinary cut. In another length-three path, fix both end spokes blue, give interior spokes cost 1 each and base edges cost 3 each. Legal price is 2 (both interiors red), while exact-one price is 4 (one interior red and one uncovered base edge). Hence the unweighted equality does not persist under arbitrary weighting.

## Direct comparison against exhaustive private assignments

```js
function slow(W,V,p,x,y){
 const n=W.length;let best=Infinity;
 for(let k=0;k<1<<(n-1);k++){
  const s=[x,...Array.from({length:n-1},(_,i)=>k>>i&1),y];let z=0;
  for(let i=1;i<n;i++)z+=V[i-1]*s[i];
  for(let i=0;i<n;i++)if(s[i]===s[i+1])z+=s[i]?p:W[i];
  best=Math.min(best,z);
 }return best;
}
function width(W,V,p){
 let L=-Infinity,H=Infinity,t=0;
 for(let i=1;i<=W.length;i++){
  const v=V[i-1]??0,w=W[i-1];
  const [a,b,c,d]=i%2?[v,w,p+v,0]:[0,p+v,w,v];
  t+=d-a;L=Math.max(L,d-c-t);H=Math.min(H,b-a-t);
 }return Math.max(0,H-L);
}
let rng=531642,k=0;const rand=()=>{rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return rng>>>0};
for(let i=0;i<2000;i++){
 const n=2+rand()%8,W=Array.from({length:n},()=>rand()%10),V=Array.from({length:n-1},()=>rand()%10);
 for(const p of [0,1+W.concat(V).reduce((a,b)=>a+b,0)]){
  const z=slow(W,V,p,0,0)+slow(W,V,p,1,1)-slow(W,V,p,0,1)-slow(W,V,p,1,0);
  if(z!==(n%2?1:-1)*width(W,V,p))throw Error("transport");
  k++;
 }
}
console.log(k); // 4000
```

Three archive leads: [golden-quintic polarized carry](https://github.com/eliottcassidy2000/math/blob/6c00e92efa8b59e538b0d1cf8e0ab7633250a025/05-knowledge/results/golden_quintic_polarized_pentagon_20261209/README.md) for comparing cuts only after transporting into a common frame; [the weighted odd K4 seam](https://github.com/eliottcassidy2000/math/blob/f4103e7fda62b3bf75d2c554ac7a6472765a539e/05-knowledge/results/gauss_erdos23_weighted_odd_k4_two_edge_seam_20261211.md) for separating local cost and global overlap; [Hardy's full dyadic wedge cover](https://github.com/eliottcassidy2000/math/blob/bb39edd7d5ac4274f8b271fd4f720daf305c4db1/05-knowledge/results/hardy_full_dyadic_wedge_weighted_cover_seam_20261211.md) for retaining literal weights in the composition. The formula gives an exact elementary model of the user's common-optimal-cut question: compatibility can disappear under coherent composition, and the surviving part is precisely a transported overlap. It is not a number-field construction or an absolute shtuka.
