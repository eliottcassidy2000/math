# Exact relaxed circular cost of a nonzero mixed radical-105 Schur block

In the rescaled radical-105 block, the free mixed problem (before signed mass and first moment are imposed) has exact minimum occupation cost **160**, even allowing a real center and circular rather than linear distances. The stable budget is 105. This is an independent check strengthening the small-block lower bounds in the [odd-three-prime classification](https://github.com/eliottcassidy2000/math/commit/9fbcf6d11c5bce2d8c20bc7c89c180b78ba8dde0/05-knowledge/results/riemann_schur_odd_three_prime_towers_injective_20261211.md) and [the independent short-chart computation](https://github.com/eliottcassidy2000/math/commit/2b744415db65c42c5fcffbf86589abdffd3dcb7b/05-knowledge/results/). No new priority claim is made for the already closed alias classification.

## Exact check

Write p=3,q=5,r=7, R=pq and N=Rr. In the standard residue split, a nonzero common value A must be represented in every one of the r slices over the R-th roots. A point at scaled frequency j in 0,...,N−1 belongs to slice j mod r and carries phase ej mod R, where er=1 mod R. This is the same common-value normalization as in the [two-prime block argument and odd extension](euclid_schur_odd_three_prime_large_minimum_20261211.md).

For any fixed support, its sum of circular distances is concave on each unit interval for the center (interior kinks are only downward antipodal kinks), so some integer center minimizes it. Shift that center to zero by cyclic translation: this permutes the slices and multiplies all common readings by the same root. The resulting integer weights at each site are min(j,N−j).

A candidate of cost below 160 must have at least one slice of cost at most floor(159/7)=22. Enumerating those cheap pivot slices across all residues yields 378 distinct nonzero readings modulo the two-prime relation space. If C is one coefficient matrix for such a reading, every other is C_{ij}+u_i+v_j. Normalize u_0=0. Every u_i lies in [−4,4] because the difference of two valid matrices has entries in [−2,2] and u_i is a difference within a column. For fixed u, optimize each v_j independently over the three possibilities that keep row zero in {−1,0,1}, discarding invalid columns. Sum the independent exact minima for the r slices. The smallest result is 160. No bound is asserted about the minimum cost of candidates that lack a cheap pivot; those already exceed 159.

Attainment in the free circular problem occurs for a unit common reading. Signed sites around center zero are
```
positive: 0, 15, 30, -30, -15
negative: 10, -25, 25, -10
```
Each slice gives the same normalized reading (in the two changed slices, use the other two terms in a zero three-cycle instead of the longer single representative). The cost is 160. The signed mass is one, so this extremizer is not itself a balanced difference of Schur inventories.

For reference, running the cheaper pivot cutoff R excludes any within-budget nonzero mixed chart in all six small odd radicals 3qr with q,r in {5,7,11,13}. This is a full chart check, not an enumeration of partitions.

## Replay

```js
function exactChart(p,q,r,cap=p*q){
 const R=p*q,N=R*r;let e=1;while(e*r%R!==1)e++;
 const W=Array.from({length:r},()=>new Uint16Array(R));
 for(let j=0;j<N;j++){let f=(e*j)%R;W[j%r][(f%p)*q+f%q]=Math.min(j,N-j);}
 const reps=new Map(),D=new Int8Array(R);let tried=0;
 for(const ww of W){
  const idx=[...Array(R).keys()].filter(i=>ww[i]<=cap).sort((a,b)=>ww[a]-ww[b]);
  function loop(i,s,ok){
   if(i===idx.length){
    if(!ok)return;
    let v=[];for(let a=1;a<p;a++)for(let b=1;b<q;b++)v.push(D[a*q+b]-D[a*q]-D[b]+D[0]);
    if(!v.some(Boolean))return;const k=v.join(",");if(!reps.has(k))reps.set(k,D.slice());tried++;return;
   }
   const j=idx[i]; loop(i+1,s,ok);
   if(s+ww[j]<=cap){D[j]=1;loop(i+1,s+ww[j],true);D[j]=-1;loop(i+1,s+ww[j],true);D[j]=0;}
  }loop(0,0,false);
 }
 const U=[];function gu(x){if(x.length===p)U.push(x);else for(let a=-4;a<=4;a++)gu(x.concat(a));}gu([0]);
 let min=Infinity,beta=null,under=0;
 for(const C of reps.values()){
  let sum=0;
  for(const ww of W){let best=Infinity;
   for(const u of U){let value=0;
    for(let b=0;b<q&&value<best;b++){
     let cb=Infinity;
     for(let v=-1-C[b];v<=1-C[b];v++){let cbv=0;
      for(let a=0;a<p;a++){let x=C[a*q+b]+u[a]+v;if(x< -1||x>1){cbv=Infinity;break;}if(x)cbv+=ww[a*q+b];}
      cb=Math.min(cb,cbv);
     }value+=cb;
    }
    best=Math.min(best,value);
   }
   sum+=best;if(sum>Math.max(N,min))break;
  }
  if(sum<min){min=sum;beta=[...C];}
  if(sum<=N)under++;
 }
 return {p,q,r,N,classes:reps.size,tried,min,beta,under};
}
const main=exactChart(3,5,7,22);
if(main.min!==160 || main.classes!==378)throw Error(JSON.stringify(main));
for(const q of [5,7,11,13])for(const r of [5,7,11,13]){
 if(q<r){const a=exactChart(3,q,r);if(a.under)throw Error(JSON.stringify(a));}
}
```
