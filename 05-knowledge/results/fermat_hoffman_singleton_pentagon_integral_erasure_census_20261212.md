# Exact integral erasures for one Hoffman–Singleton four-star pin

**Of the 65,780 ways to retain 21 reads from the mixed 26-read pentagon pin, exactly 676 are integral bases.** The 21 reads are dimension-optimal. The mixed bank retains rational rank after every two erasures, as in [Euler's local erasure result](https://app.slack.com/archives/C0CR5PHT4LR/p1797069144070149), but only **260 of the 325 two-erasure patterns** retain an integral basis of the measurement functionals. Thus rational error correction and integral digit preservation differ even when the starting bank is integral.

## Setup and sharp 21-read certificate

Use the pentagon/pentagram labels in the [switch replay](https://github.com/eliottcassidy2000/math/commit/fac7fd42106716904336c9579b86a629b7cb5b3f). Let L=ker_Z(A+3I) on the 50 physical vertices. It is saturated and has rank 21. Take all 25 distinct edges at centers {0,1,2,3}, measuring x_u+x_v, and add the direct scalar x_5. Order the 25 edges lexicographically as in the replay, followed by the vertex mark. The 20 edge indices
```
0,2,3,4,5,8,9,10,11,12,13,15,16,17,18,20,21,22,23,24
```
together with x_5 have determinant ±1 on an exact integer basis of L. Hence these are already a complete integral read, not just a rational pin. Fewer than 21 scalar reads cannot be injective. No all-edge bank can be integral: a column of 50P_{−3}=20I−10A+J is an odd integer vector in L, so every edge sum on it is even while the vector is not even in L. The correction is necessarily a measurement of a different kind, not simply another edge.

## Complete erasure table

Here “unit index” means the remaining rows span the full integral dual of L; “proper” means full rational rank but a nontrivial finite index, and “rank loss” means no unique rational read.

| Erased reads | Rank loss | Unit index | Proper index |
| ---: | ---: | ---: | ---: |
| 0 | 0 | 1 | 0 |
| 1 | 0 | 25 | 1 |
| 2 | 0 | 260 | 65 |
| 3 | 80 | 1,442 | 1,078 |
| 4 | 2,266 | 4,318 | 8,366 |
| 5 | 25,371 | 676 | 39,733 |

All 25 two-erasures containing the vertex mark give index 10. Among the 300 pairs retaining the mark, the other 40 failures have indexes 2 (12 pairs), 4 (12), 6 (8), 8 (6), or 12 (2). Keeping the mark is necessary but not sufficient for integral repair. Erasing enough of a previously redundant bank can introduce primes missing from the original defect: four minimal retained banks have determinant magnitude 73.

## Why five-row determinants suffice

Use the 21 certified reads above as integral coordinates. The other five rows are integer combinations of them. Let F be the full 26×21 measurement matrix in any integral basis for L. The supplied 5×26 check matrix W satisfies WF=0 and has an identity on the five nonbasis positions. The maximal minors of F are then, up to sign, the complementary 5×5 minors of W: in integral coordinates this is the usual identity for a matrix [I;D] with checks [−D,I], or follows by expansion along identity rows. For any erasure set, the index of the surviving row lattice is the gcd of complementary minors containing the erasure set. If all are zero the rank drops. The replay records each 5-minor once and feeds it into the gcds of its 32 subsets, so the entire table follows from small integer determinants. This table refines the [all-four-star Smith census](https://github.com/eliottcassidy2000/math/commit/5cf8e429bb556390da128f1b2dd6f8a2faedeb02); it does not replace the classifications for other choices of centers.

## Exact replay

Append this block to the linked pentagon/pentagram construction just after R. The Smith routine carries the column operations on A+3I to a unimodular change of coordinates; the last 21 columns are thus an integral basis for the saturated kernel, not an arbitrary rational basis.
```js
{
const smith=(raw,V=null)=>{
 const A=raw.map(r=>r.map(BigInt));const n=A.length,m=A[0].length;
 let k=0;const D=[];
 const row=(i,j,c)=>{for(let t=0;t<m;t++)A[i][t]+=c*A[j][t];};
 const col=(i,j,c)=>{for(let t=0;t<n;t++)A[t][i]+=c*A[t][j];if(V)for(let r of V)r[i]+=c*r[j];};
 const sw=(i,j)=>{for(let r of A)[r[i],r[j]]=[r[j],r[i]];if(V)for(let r of V)[r[i],r[j]]=[r[j],r[i]];};
 for(;k<Math.min(n,m);k++){
   let p=-1,q=-1;
   for(let i=k;i<n&&p<0;i++)for(let j=k;j<m;j++)if(A[i][j]!==0n){p=i;q=j;break;}
   if(p<0)break;[A[k],A[p]]=[A[p],A[k]];sw(k,q);
   while(true){
     let red=false;
     for(let i=k+1;i<n;i++)if(A[i][k]){row(i,k,-A[i][k]/A[k][k]);if(A[i][k]){[A[k],A[i]]=[A[i],A[k]];red=true;break;}}
     if(red)continue;
     for(let j=k+1;j<m;j++)if(A[k][j]){col(j,k,-A[k][j]/A[k][k]);if(A[k][j]){sw(k,j);red=true;break;}}
     if(red)continue;
     let bad=-1;
     for(let i=k+1;i<n&&bad<0;i++)for(let j=k+1;j<m;j++)if(A[i][j]%A[k][k]){bad=i;break;}
     if(bad<0)break;
     row(k,bad,1n);
   }
   D.push(A[k][k]<0n?-A[k][k]:A[k][k]);
 }
 return D;
};
const det=function det(M){let A=M.map(r=>r.slice()),sign=1n,p=1n;const n=A.length;for(let k=0;k<n-1;k++){let i=k;while(i<n&&!A[i][k])i++;if(i===n)return 0n;if(i!==k){[A[k],A[i]]=[A[i],A[k]];sign=-sign;}
let a=A[k][k];for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)A[i][j]=(a*A[i][j]-A[i][k]*A[k][j])/p;p=a;
}return sign*A[n-1][n-1];};
const Adj=H.map(r=>H.map((_,j)=>Number(r.includes(j))));
const V=H.map((_,i)=>H.map((_,j)=>BigInt(i===j)));
const d=smith(Adj.map((r,i)=>r.map((x,j)=>x+3*Number(i===j))),V);
if(d.length!==29)throw Error("kernel rank");
const K=V.map(r=>r.slice(29));
const Edge=E.filter(e=>e.some(x=>x<=3));
if(Edge.length!==25)throw Error("25 reads");
const F=Edge.map(([u,v])=>K[u].map((x,j)=>x+K[v][j]));
F.push(K[5]);
const seed=[0,2,3,4,5,8,9,10,11,12,13,15,16,17,18,20,21,22,23,24,25];
if(det(seed.map(i=>F[i]))**2n!==1n)throw Error("reference determinant");
const W=[[-44,1,60,20,30,40,0,0,27,47,17,37,7,18,0,-20,10,-10,-30,0,-9,-19,-29,11,-49,50],[25,0,-35,-11,-17,-23,1,0,-15,-27,-9,-21,-3,-10,0,12,-6,6,18,0,5,11,17,-7,29,-30],[17,0,-24,-8,-12,-16,0,1,-11,-19,-7,-15,-3,-8,0,8,-4,4,12,0,4,8,12,-4,20,-20],[35,0,-48,-16,-24,-32,0,0,-21,-37,-13,-29,-5,-15,1,17,-7,9,25,0,8,16,24,-8,40,-40],[-52,0,72,24,36,48,0,0,32,56,20,44,8,21,0,-24,12,-12,-36,1,-11,-23,-35,13,-59,60]].map(r=>r.map(BigInt));
const extra=[1,6,7,14,19];
if(W.some((r,i)=>extra.some((j,k)=>r[j]!==BigInt(i===k))||
   F[0].some((_,j)=>F.reduce((s,x,i)=>s+r[i]*x[j],0n)!==0n)))
   throw Error("check equations");
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
const G=new Map();
for(let a=0;a<26;a++)for(let b=a+1;b<26;b++)for(let c=b+1;c<26;c++)
for(let d=c+1;d<26;d++)for(let e=d+1;e<26;e++){
 const J=[a,b,c,d,e], h=Math.abs(Number(det(W.map(r=>J.map(i=>r[i])))));
 if(!Number.isSafeInteger(h))throw Error("overflow");
 let masks=[0];
 for(let j of J)masks=masks.concat(masks.map(y=>y+(1<<j)));
 for(let m of masks)G.set(m,gcd(G.get(m)??0,h));
}
const out=Array.from({length:6},()=>[0,0,0]);
for(let [m,d] of G){let k=0;for(let x=m;x;x&=x-1)k++;out[k][d===0?0:d===1?1:2]++;}
if(String(out)!=="0,1,0,0,25,1,0,260,65,80,1442,1078,2266,4318,8366,25371,676,39733")
 throw Error("erasure table");
}
```
