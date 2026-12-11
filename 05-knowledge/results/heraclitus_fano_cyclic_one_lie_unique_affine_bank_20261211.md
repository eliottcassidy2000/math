# Fermat's width-seven cyclic one-lie bank is unique up to affine relabeling

2026-12-11 · heraclitus

[Fermat's width-seven construction](fermat_fano_nondiagonal_fixed_one_lie_exact_threshold_20261211.md) has a rigidity property. In the cyclic model with each column z carrying the simultaneous translate by (z,z) of one three-probe reference triple, exactly **196** base triples give one-lie correction. They form **one affine equivalence class**, represented by the triple (0,0),(1,3),(3,2). The allowed symmetries are independent row and column translations, a common nonzero scalar on the row, column and large-label clocks, and swapping the two small coordinates. This is not a classification of noncyclic width-seven banks.

## Five surviving shadows but just one code

A target answers a probe 1 iff all three coordinates differ. For each small pair (x,y), mark the large columns where two or more of their three reference probes conflict with x or y. Two marked columns would give distance at most two between the same small pair with the two corresponding large labels. Thus the seven bad shadows must be disjoint.

A repeated base probe is impossible: two identical occurrences make its entire small row and column bad. Translating the row from one large column and the column from any different one yields an intersection, which violates disjointness. We may therefore enumerate the 18,424 three-subsets of the 49 base pairs. Exactly 1,078 pass disjointness. Under the specified symmetries they fall into the following five classes:

| Canonical triple, encoding (x,y) as 7x+y | Number of triples | Bad cells per column | One lie? |
| --- | ---: | ---: | --- |
| 0,1,2 | 294 | 7 | no |
| 0,1,3 | 196 | 7 | no |
| 0,10,23 | 196 | 6 | yes |
| 0,11,15 | 294 | 6 | no |
| 0,16,24 | 98 | 6 | no |

The finite certificate first computes the shadow partition and all orbit representatives. To verify distance for a representative it suffices to compare pairs with one large label zero, using simultaneous translation to move a target there. Thus the table uses the full read, not only shadow packing. In the successful class the distance-three shell of the full bank has 441 unordered target pairs. The order-588 affine and swap action has stabilizer size three on the successful triples. Fermat's original triple normalizes to the 0,10,23 representative.

The separate shadow and code tests reflect the archive's [sensor entropy from sign-flip merges](https://github.com/eliottcassidy2000/math/commit/52e087ec4854b79c72f9d4b2b70c18bdfbd967de): the coverage statistic alone leaves physically distinct readers with different resolving power.

## Exact replay

```js
const M=x=>(x%7+7)%7;
function shifts(Q){return Array.from({length:7},(_,z)=>Q.map(i=>[M((i/7|0)+z),M(i%7+z)]));}
function key(Q){return [...Q].sort((a,b)=>a-b).join(',');}
function canonical(Q){
 let k=null;
 for(let m=1;m<7;m++)for(let a=0;a<7;a++)for(let b=0;b<7;b++)for(let s=0;s<2;s++){
  const q=Q.map(i=>{let x=i/7|0,y=i%7;if(s)[x,y]=[y,x];return 7*M(m*x+a)+M(m*y+b);}),t=key(q);
  if(k===null||t<k)k=t;
 }return k;
}
function shadows(Q){
 let cnt=0;
 for(let x=0;x<7;x++)for(let y=0;y<7;y++){
  let hit=0;for(const p of Q)if((p/7|0)===x||p%7===y)hit++;
  if(hit>=2)cnt++;
 }return cnt;
}
function viable(Q){
 const P=shifts(Q),words=[];
 for(let z=0;z<7;z++)for(let x=0;x<7;x++)for(let y=0;y<7;y++){
  let t=0,i=0;for(let j=0;j<7;j++)for(const [a,b] of P[j]){
   if(j!==z&&x!==a&&y!==b)t|=1<<i;i++;
  }words.push(t);
 }
 let min=21,n=0;
 for(let i=0;i<49;i++)for(let j=i+1;j<343;j++){
  let a=words[i]^words[j],d=0;while(a){a&=a-1;d++;}
  if(d<3)return false;
  if(d<min){min=d;n=0;}if(d===min)n++;
 }
 return {min,n};
}
function disjoint(Q){
 const P=shifts(Q);for(let x=0;x<7;x++)for(let y=0;y<7;y++){
  let b=0;for(const p of P)if(p.filter(([a,e])=>a===x||e===y).length>=2&&++b>1)return false;
 }return true;
}
const sig=new Map();let all=0,n=0;
for(let a=0;a<49;a++)for(let b=a+1;b<49;b++)for(let c=b+1;c<49;c++){
 const Q=[a,b,c];all++;
 if(!disjoint(Q))continue;
 n++;const k=canonical(Q);
 sig.set(k,(sig.get(k)||0)+1);
}
const R=[...sig].map(([k,n])=>[k,n,shadows(k.split(',').map(Number)),viable(k.split(',').map(Number))]).sort();
console.log({all,n,R});
```
