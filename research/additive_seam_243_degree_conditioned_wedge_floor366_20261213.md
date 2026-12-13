# The unrestricted 243-row ternary seam has at least 366 zero pairs

**Follow-up.** [The one-anchor harmonic bound](https://github.com/eliottcassidy2000/math/blob/3562988bba3b37020acecc4c773fc4a095543f4e/research/additive_seam_243_one_anchor_harmonic_floor391_20261213.md) now gives 391 zero pairs. The degree-stratified certificate below is retained as a different method, not the current strongest bound.

**Status: PROVED (finite integer calculation with replay).** The zero graph comes from unrestricted covector rows on the named ternary space F₃⁵. Its zero-pair count is at least **366**, improving the [362 global truncation bound](https://github.com/eliottcassidy2000/math/blob/0311179b9a7e782fbcd2382fa395436fe6bfa6dd/research/littlewood_ternary_seam_243_truncated_wedge_floor362_20261213.md). Affine averaging raises the density floor in all higher ranks to 366/29403 = **122/9801**. No attainment claim is made.

## Couple the global and local sides through maximum degree

Let M be the number of edges and Δ the maximum degree of the zero graph. There are 243 vertices, so with M≥362 we have Δ≥3. The usual lower bound on the global wedge count W is W≥4M−729, by summing binom(t,2)≥2t−3 over vertices. At a vertex of degree Δ use the exact value instead. Thus
```
B = 4M−729 + binom(Δ,2)−2Δ+3 ≤ W.
```
This penalty grows quadratically with Δ. It is important that the same Δ also limits every local graph: every local degree minus one is at most Δ−1. Keeping the global bonus while forgetting that local cap, or using just the crude local cap (Δ−1)m, does not give this floor.

The [362 proof](https://github.com/eliottcassidy2000/math/blob/0311179b9a7e782fbcd2382fa395436fe6bfa6dd/research/littlewood_ternary_seam_243_truncated_wedge_floor362_20261213.md) supplies the local cover lower bound t(m) from the projective cap inequality. With local m=39+e and D=m−t(m), sort the positive degree-minus-one entries as x₁≥x₂≥⋯. Then Σxᵢ≤3D and the first k sum to at most D+binom(k,2). These follow, respectively, from random-order independent-set selection and choosing the top k vertices plus one endpoint per uncovered edge. Adding x₁≤Δ−1 to exactly this prefix program gives upper bound U(D,Δ) on local wedges.

Each global wedge appears in at least 13 affine four-flats. The excesses of the 363 flats sum to E=40M−39·363. As a flat cannot contain more than W global wedges, dividing by W gives
```
13 ≤ Σ_F min(1, U_F/W) ≤ Σ_F min(1,U_F/B).
```
Consequently the necessary budget is 13B. For each fixed Δ, unbounded knapsack at capacity E upper bounds what the flats could supply, even allowing more flats than the physical 363. A flat of excess zero is a matching; on other flats use the minimum of B, binom(m,2), (Δ−1)m and U(D,Δ). When D≥66 the implementation omits the prefix bound, making the relaxation only weaker.

The table gives the largest margin (relaxed capacity minus 13B) over Δ=3,…,242. Cheap caps can be used without the prefix refinement whenever they already exclude that degree.

| M | largest margin |
|---:|---:|
| 362 | −136 |
| 363 | −35 |
| 364 | −247 |
| 365 | −173 |
| 366 | +453 |

Thus 362–365 are impossible; the cited earlier bound excludes all smaller values. The same relaxation leaves some possible Δ at 366, so this certificate does not decide that value. The global upper construction and the 81-row question are untouched. This is a use of a shared extremal parameter as a side constraint between two local/global bounds, not a new cap estimate.

## Replay
Save this block as a JavaScript file and run it with Node. All variables used in the dynamic programs are exact integers in the given ranges.

```js

const C2=k=>k*(k-1)/2;
const cap=[0,1,2,4,10,30];
function cover(m){
 for(let a=55;a>=1;a--){
   const t=82-a,d=54-a+(a%3===1?1:0), w=Math.floor(d/2);
   if(t<=m&&(w>=cap.length||2*t-m<=cap[w]))return t;
 }
 throw Error("cover "+m);
}
function degree(D,Delta){
 let best=0,states=new Map([[Math.min(D,Delta-1),0]]);
 for(let k=1;k<=3*D;k++){
   const n=new Map(), cap=Math.min(3*D,D+C2(k));
   for(const [key,old] of states){
     const s=Math.floor(key/(D+1)), p=key%(D+1);
     for(let x=1;x<=Math.min(p,cap-s);x++){
       const j=(s+x)*(D+1)+x,v=old+C2(x+1);
       if(v>(n.get(j)??-1))n.set(j,v);
       best=Math.max(best,v);
     }
   }
   states=n;
 }
 return best;
}

let memo=new Map();
function U(d,k){k=Math.min(k,d+1);const key=d*256+k;if(!memo.has(key))memo.set(key,degree(d,k));return memo.get(key);}
function kn(E,V){const dp=new Int32Array(E+1);for(let i=1;i<=E;i++)for(let j=1;j<=i;j++)dp[i]=Math.max(dp[i],dp[i-j]+V[j]);return dp[E];}
for(let M=362;M<=366;M++){
 const E=40*M-39*363,W=4*M-729,fail=[],best=[];
 const ms=Array.from({length:E+1},(_,e)=>39+e), ds=ms.map(m=>m-cover(m));
 const list=ds.map(x=>x<66?U(x,243):Infinity);
 for(let k=3;k<=242;k++){
 const B=W+C2(k)-2*k+3;
 const V=ms.map((m,e)=>e===0?0:Math.min(B,m*(k-1),list[e],C2(m)));
 let v=kn(E,V); if(v>=13*B){
   const X=V.map((b,e)=>e>0&&ds[e]<66?Math.min(b,U(ds[e],k)):b);v=kn(E,X);
 }
 if(v>=13*B)fail.push(k);best.push([v-13*B,k,v,13*B]);
 }const margin=Math.max(...best.map(x=>x[0]));
 const expect=[-136,-35,-247,-173,453][M-362];
 if(margin!==expect || (M<366 && fail.length))throw Error(JSON.stringify({M,fail,margin}));
 console.log({M,margin,unexcludedDegrees:fail});
}

```
