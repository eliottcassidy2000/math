# Shared-source Gilbreath cones need few entry bits without output-wall colors

The [off-wall color observer](https://github.com/eliottcassidy2000/abstract-structures/blob/b05730b7dc14b4e1c99900b1b477621d41164292/abstract-concepts/gilbreath-off-wall-adaptive-residue-color-budget.md) uses intervals; the [antipodal borrow observer](https://github.com/eliottcassidy2000/abstract-structures/blob/f2f6ab8518ba196157975b4d217138161c1d6a54/abstract-concepts/gilbreath-colored-high-bit-rule90-antipodal-borrows.md) treats unknown borrows independently. Preserve the actual identification of repeated source cells instead. In each of the five capped bands of the first 8,192 half-gaps, give the entry row's low residues, a common cap below 2M, and the mod-M colors **off** the subsequent left wall. The first four bands then each need exactly two named entry high-bit reads to certify their whole wall high-bit word; the cap-three band needs four. No later wall color is supplied. These are separate calibrated cone tests, not a prime-specific wall proof or a bound on the number of off-wall colors.

| M | Entry→last, absolute depths | Consistent entry completions | Completions with some wall value ≥M | Min named reads | One minimum, zero-based |
|---:|:---|---:|---:|---:|:---|
| 32 | 0→5 | 26 | 18 | 2 | 0,2 |
| 16 | 5→24 | 10 | 6 | 2 | 0,3 |
| 8 | 24→45 | 10 | 8 | 2 | 0,3 |
| 4 | 45→55 | 14 | 11 | 2 | 0,2 |
| 2 | 55→64 | 1024 | 804 | 4 | 0,2,4,6 |

Entry reads are taken with their actual values. With all wall low colors additionally given, the first four optima drop from two bits to one. Those unchanged high bits certify the threshold M for their band, which means at most one only in the final M=2 band. The last row recovers [Newton's four-bit certificate](https://github.com/eliottcassidy2000/math/blob/2d466b8659f73c788ed98acdb09d4d995071163c/research/gilbreath-cap-three-four-entry-bits-close-last-borrow-band.md) exactly.

## Exact shared-source verifier

A wall segment of length n−1 can see only the first n entry values. Append an entry value (one of its two high-bit choices), then compute just the newly completed rightmost diagonal of the dependency cone. Reject if any available off-wall color disagrees. Keep the actual named entry bit throughout this recursion; separate copies of a source can never disagree. At a terminal leaf record its wall high-bit word. Mark each failing leaf by the set of its entry coordinates differing from the actual seed. A read set suffices exactly when it hits every failing mask. The minimum is also an adaptive lower bound on the actual transcript: if a failing completion agrees on the actual branch's queried sites, adaptive selection cannot distinguish the two along that branch. The replay checks both wall-color conventions using the same recursion.

The local two-band/triangle comparison from the [Gilbreath sibling-toll observer](https://github.com/eliottcassidy2000/abstract-structures/blob/67f8caffc02bf1f1275035c6d1fdc221cf08fe44/abstract-concepts/gilbreath-residue-colored-sibling-toll-path-observer.md) thus benefits from keeping positional identification, not only the number of residue classes. The arithmetic problem of obtaining the interior colors and capped bands from the primes remains.

```js
const K=8192,L=85000,sv=new Uint8Array(L),p=[];
for(let n=2;n<L&&p.length<K+2;n++)if(!sv[n]){p.push(n);if(n*n<L)for(let m=n*n;m<L;m+=n)sv[m]=1;}
if(p.at(-1)!==84053)throw Error("primes");
const rows=[Int16Array.from({length:K},(_,i)=>(p[i+2]-p[i+1])/2)];
for(let t=0;t<64;t++)rows.push(rows[t].slice(1).map((x,i)=>Math.abs(rows[t][i]-x)));
function cone(M,s,t,off=false){
 const n=t-s+1,I=rows[s],entry=[],sig=new Set(),bad=[];let count=0,minWeight=n+1,firstMask=-1,best=0;
 const lo=I.slice(0,n).map(x=>x%M), highs=I.slice(0,n).reduce((m,x,i)=>m|((x>=M)<<i),0);
 function rec(i,v,mask,wall){
   if(i===n){count++;sig.add(wall);if(wall){bad.push(mask^highs); const w=(mask^highs).toString(2).replace(/0/g,"").length;
     if(w<minWeight){minWeight=w;firstMask=mask^highs;}
   }return;}
   for(let b=0;b<=1;b++){
     let u=[lo[i]+M*b], ok=true;
     for(let j=1;j<=i;j++){
       const d=Math.abs(v[j-1]-u[j-1]);u.push(d);
       if((!off||i!==j) &&d%M!==rows[s+j][i-j]%M){ok=false;break;}
     }
     if(ok)rec(i+1,u,mask|(b<<i),i?wall|((u[i]>=M)<<(i-1)):wall);
   }
 }
 rec(0,[],0,0);
 const poss=[...sig].reduce((a,b)=>a|b,0);
 const fam=[];
 function comb(i,left,mask){if(!left){if(bad.every(x=>x&mask))fam.push(mask);return;}for(let j=i;j<=n-left;j++)comb(j+1,left-1,mask|(1<<j));}
 for(let h=0;!fam.length&&h<=n;h++)comb(0,h,0);
 const ix=m=>Array.from({length:n},(_,i)=>i).filter(i=>m>>i&1);
 return [M,s,t,count,sig.size,poss,bad.length,minWeight,firstMask,ix(fam[0]).length,fam.length,fam.slice(0,4).map(ix)];
}
const result=[[32,0,5],[16,5,24],[8,24,45],[4,45,55],[2,55,64]].map(x=>[cone(...x),cone(...x,true)]);

if(result.map(r=>r[1][3]).join()!=="26,10,10,14,1024"||
 result.map(r=>r[1][6]).join()!=="18,6,8,11,804"||
 result.map(r=>r[1][9]).join()!=="2,2,2,2,4"||
 result.map(r=>r[0][9]).join()!=="1,1,1,1,4")throw Error("census");
```
