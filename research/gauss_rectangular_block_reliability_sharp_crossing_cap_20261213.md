# Rectangular block masks: sharp k−2 reliability reversals and the first three-block crossings

The first symmetric-square block crossing found by [Hadamard](https://github.com/eliottcassidy2000/math/commit/78bfaf63353a0cb40787776e899242470abf85d6) and [Neményi](https://github.com/eliottcassidy2000/math/commit/928cfb383fe82f40b33397be8cc1f4672ecf09bd) requires four blocks and outer width 21. This changes when each paired block is allowed to have different row and column widths. Even on an outer **square**, no symmetry of individual blocks is needed.

**Sharp bound.** For k≥2 rectangular blocks in each of two masks with the same cut ranks and common inner dimension, the optimized equilateral reliability curves have at most **k−2 strict order reversals**. Every k≥2 attains this bound with integer masks, even if the two outer arrays must be square. For k≥3 the corresponding Rényi reversals can be placed in any k−2 prescribed disjoint interior exponent intervals. The claim is about the marked two-error spectral model, not running times of arbitrary multiplication algorithms or an arithmetic descent theorem.

## Why rectangles buy one extra reversal

Use the [Arithmetic tensor geometry two-error bound](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269ca/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L234-L305) via [disjoint block type classes](https://github.com/eliottcassidy2000/math/commit/1b7311c338371de6ee08ce3bffadd3166c68a303) and the [exponential-error KL curve](https://github.com/eliottcassidy2000/math/commit/4ca652baf331578b8feb9e7a3e6621c4c1bafaa2). For row sizes u_i, column sizes v_i and inner size j, put x_i=u_i v_i and S=Σx_i. The cut ranks are (jΣu_i,jΣv_i,S), squared norm is jS, and normalized area law is x_i/S. The [exact variation-transfer theorem](https://github.com/eliottcassidy2000/math/commit/5830023015f832e34f0bebd25a0a387598c57805) applies directly to those laws: the number of strict reversals is the sign variation of D(q)=Σx_i^q−Σy_i^q for 2/3<q<1, with strict endpoint signs interpreted by continuity.

For Q_x(t)=∏(t+x_i), equality of S cancels the two highest terms of Q_x−Q_y, leaving degree at most k−2. Since both polynomials are positive for t≥0, L(t)=log(Q_x/Q_y) changes sign at most k−2 times there. For 0<q<1 integration by parts gives
```
I(q)=∫₀∞ t^(q−1) L(t) dt = [π/(q sin(πq))] D(q).
```
Indeed t^q/(t+x)=t^(q−1)−x t^(q−1)/(t+x); cancel the first terms and apply the beta integral. The k and S equalities give convergence. Multiplying L by log(t/t₀) removes one sign change at t₀. The Mellin transform of this new density is, up to a positive factor, the derivative of I(q)/t₀^q. By Rolle, induction bounds the number of distinct real zeros of I in (0,1) by the number of sign switches of L, unless the two laws coincide. This proves the claimed cap. For symmetric blocks S=Σu_i² and the width sums impose the extra moment. This is why the symmetric width-polynomial cap is k−3, not k−2.

## Sharpness with exactly k blocks of each mask

Choose k−2 rational points z_i in (1/2,1), with 1+log₈(z_i) lying in the prescribed disjoint intervals. Put x_j=8^j for j=0,…,k−1. Let δ_j be the rational coefficients of
```
P(z)=(z−1) ∏ᵢ(z−z_i) = Σⱼ δ_j z^j.
```
In particular Σδ_j=0, so the area list y_j=x_j+τδ_j has exactly the same sum for every rational τ. For positive small τ all areas stay positive and
```
lim_{τ→0} (Σ y_j^q−Σ x_j^q)/τ = q P(8^(q−1)).
```
Every chosen root is simple. Pick one test exponent between each pair of consecutive roots and on either side. Strict alternating signs persist at those finitely many tests for sufficiently small positive rational τ. Clearing denominators preserves those signs and the common area sum, so the upper bound forces exactly k−2 reversals. For k=2 the conclusion is just the zero cap.

To realize any such integer area list, use (u_i,v_i)=(1,x_i). Both masks have outer size k×S. To make them square, use (u_i,v_i)=(S,k x_i), which gives common outer size kS×kS and multiplies every area by kS, without changing its normalized law. This uses exactly k blocks, not common padding.

## The first three-block examples

Two blocks never reverse by the upper bound. With three blocks, one reversal occurs iff Σx_i^(2/3)−Σy_i^(2/3) and Σx_i log(x_i)−Σy_i log(y_i) have the same strict sign. Indeed D(1)=0, and the sign just left of 1 is opposite its derivative; the normalized transform of a one-switch L is strictly monotone. A tie at either endpoint cannot leave an interior sign reversal. Thus Shannon's endpoint is decided by an exact integer comparison of ∏x_i^x_i and ∏y_i^y_i.

| Extremal criterion | Outer size | Area laws (before common normalization) |
|---|---:|:---|
| Smallest possible longer side | 6×8 | (1,8,9) vs (2,4,12) |
| Smallest possible square | 9×9 | (2,12,16) vs (4,6,20) |
| Smallest possible total retained area, 11 | 3×11 | (1,4,6) vs (2,2,7) |

Both 3×11 and 6×8 minimize the sum of the outer sides (14). As all sides are at least 3, the least outer area is consequently 33 at 3×11. For 6×8, use row sizes (1,2,3) on both sides and column sizes (1,4,3) versus (2,2,4). For 9×9 use common columns (2,3,4) and rows (1,4,4) versus (2,2,5). Uniqueness statements from the census are for area-law pairs at the displayed extremal dimensions, not for all factorizations of their blocks.

The exact replay enumerates both dimensions and partitions the masks by retained cell count; identical area multisets give identical curves and are deduplicated. The early filter checks that the degree-one polynomial difference can change sign on the positive axis. The q=2/3 sign is certified with integer cube-root isolations of width 10^−12, never floating point. The tiny area check separately enumerates all integer triples, irrespective of factorizability.

```js
function* compositions(n,k,min=1){if(k===1){if(n>=min)yield [n];return;}for(let i=min;i<=n-k+1;i++)for(const a of compositions(n-i,k-1,1))yield [i,...a];}
function* sortedComps(n,k,min=1){if(k===1){if(n>=min)yield [n];return;}for(let i=min;i*k<=n;i++)for(const a of sortedComps(n-i,k-1,i))yield [i,...a];}
const sum=a=>a.reduce((s,x)=>s+x,0);
const mom1=a=>a.reduce((s,x)=>s*BigInt(x)**BigInt(x),1n);
const e2=a=>a[0]*a[1]+a[0]*a[2]+a[1]*a[2],e3=a=>a[0]*a[1]*a[2];
const S=10n**12n, pool=new Map();
function cub(x){if(!pool.has(x)){const z=BigInt(x)**2n*S**3n;let L=0n,R=BigInt(x)*S+1n;while(R-L>1n){const M=(R+L)>>1n;if(M**3n<=z)L=M;else R=M;}pool.set(x,L);}return pool.get(x);}
function power(a,b){const d=a.reduce((s,v)=>s+cub(v),0n)-b.reduce((s,v)=>s+cub(v),0n);if(d>3n)return 1;if(d< -3n)return -1;throw Error("indeterminate exact interval: "+a+" / "+b);}
function crosses(a,b){
 const dl=e2(a)-e2(b),dc=e3(a)-e3(b);
 if(!dl||!dc||Math.sign(dl)===Math.sign(dc))return false;
 const x=mom1(a),y=mom1(b);
 if(x===y)return false;
 return (x>y?1:-1)===power(a,b);
}
function box(r,c){
 const buckets=new Map();let paircount=0,candidates=0;const hits=[];
 for(const a of sortedComps(r,3))for(const b of compositions(c,3)){
  const x=a.map((v,i)=>v*b[i]).sort((i,j)=>i-j), n=sum(x),key=x.join();
  if(!buckets.has(n))buckets.set(n,new Map());
  if(!buckets.get(n).has(key))buckets.get(n).set(key,[x,a,b]);
 }
 for(const [n,M] of buckets){const b=[...M.values()];for(let i=0;i<b.length;i++)for(let j=0;j<i;j++){
  paircount++;const a=b[i][0],c=b[j][0];
  if((e2(a)-e2(c))*(e3(a)-e3(c))<0)candidates++;
  if(crosses(a,c))hits.push([n,...[b[i],b[j]].sort((x,y)=>x[0][0]-y[0][0])]);
 }}
 return [paircount,candidates,hits];
}
const extremals=[], stats=[0,0];
for(let r=3;r<=9;r++)for(let c=r;c<=Math.max(9,14-r);c++){
 const [p,b,hits]=box(r,c);stats[0]+=p;stats[1]+=b;
 if(c<=8||r+c<=14||r===c)for(const H of hits)extremals.push([r,c,H]);
}

const tiny=[];
for(let n=3;n<=11;n++){
 const lists=[...sortedComps(n,3)];
 for(let i=0;i<lists.length;i++)for(let j=0;j<i;j++)
   if(crosses(lists[i],lists[j]))tiny.push([n,lists[j],lists[i]]);
}
const ex=[[3,11,[11,[[1,4,6],[1,1,1],[1,4,6]],[[2,2,7],[1,1,1],[2,2,7]]]],[6,8,[18,[[1,8,9],[1,2,3],[1,4,3]],[[2,4,12],[1,2,3],[2,2,4]]]],[9,9,[30,[[2,12,16],[1,4,4],[2,3,4]],[[4,6,20],[2,2,5],[2,3,4]]]]];
if(JSON.stringify(stats)!=="[1133,64]"||JSON.stringify(extremals)!==JSON.stringify(ex)||
   JSON.stringify(tiny)!=="[[11,[1,4,6],[2,2,7]]]")throw Error("bad extremal census");
console.log({stats,extremals,tiny});

```
