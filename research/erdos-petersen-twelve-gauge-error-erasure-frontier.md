# Announced erasures in the twelve regular Petersen gauges

Use the nine named relative sign bits of the twelve regular gauges, not arbitrary physical edge reads. The gauges come from [Shannon's two simplex frames](https://github.com/eliottcassidy2000/math/blob/a04a0bdd8c8f0fe560151437249d77bbb8bb6a0f/research/shannon-petersen-regular-gauge-twelve-simplex-frames-rook-read-budget.md). [Euler's no-erasure adaptive bounds](https://github.com/eliottcassidy2000/math/blob/644ea75b4c90a2847326e0f6f1103e9ce3aea19d/research/euler-petersen-adaptive-regular-gauge-reads.md) are the first column below. All budgets count attempted reads and forbid rereads.

| Faults | Fixed, 0/1/2/3 erasures | Adaptive, 0/1/2/3 erasures |
|---|---:|---:|
| No wrong bit | 5 / 6 / 8 / 9 | 4 / 5 / 6 / 7 |
| At most one wrong bit | 8 / 9 / impossible / impossible | 7 / 8 / impossible / impossible |

Four erasures alone, or two wrong bits, make identification impossible even adaptively. Indeed the full code has distance 4, and a common corrupted full record for two words can be answered consistently along any queried path. In the possible adaptive cases the adversary can spend all erasures first. The residual depth is at least 4 with no error by counting leaves and at least 7 with one error by 12·7>2^6 (pad an early leaf with unread sites). The replay proves the matching upper bounds and certifies the fixed banks by projected distances. Optimal fixed banks in the no-wrong-bit row number 108,12,9,1 respectively.

Node.js replay; the canonical masks are obtained from the triple-intersection formula. The search builds an actual strategy by keeping separate candidate masks for zero and one error; the third branch leaves both masks unchanged but spends an erasure and removes the physical site.

```js
const M=[7,11,13,19,21,25,35,37,41,49];
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
const S=M.map((x,i)=>M.map((y,j)=>i===j?0:2*pop(x&y)-3));
const C=[];
for(let x=0;x<512;x++){
 const d=[1,...Array.from({length:9},(_,i)=>(x>>i&1)?-1:1)];
 const a=S.map((r,i)=>d[i]*r.reduce((s,v,j)=>s+v*d[j],0));
 if(a.every(t=>t===a[0])) C.push(x);
}
const K=Array.from({length:9},(_,j)=>C.reduce((a,x,i)=>a+((x>>j&1)<<i),0));
function fixed(e,s){
 let best=10,count=0;
 for(let x=1;x<512;x++){
  const z=pop(x);
  if(z>best || !C.every((a,i)=>C.every((c,j)=>i===j||pop((a^c)&x)>=2*e+s+1))) continue;
  if(z<best){best=z;count=0} count++;
 }
 return [best,count];
}
function adaptive(e,s){
 const seen=new Map(),F=(1<<C.length)-1;
 function go(left,h,a,b,r){
  if(pop(a|b)<=1)return true;
  if(!h)return false;
  const key=[left,h,a,b,r].join();
  if(seen.has(key))return seen.get(key);
  let v=false;
  for(let j=0;j<9;j++)if(left>>j&1){
   const x=left^(1<<j),m=K[j];
   if(go(x,h-1,a&m,(b&m)|(e?a&~m:0),r)&&
      go(x,h-1,a&~m,(b&~m)|(e?a&m:0),r)&&
      (!r||go(x,h-1,a,b,r-1))){v=true;break}
  }
  seen.set(key,v);return v;
 }
 for(let q=0;q<=9;q++)if(go(511,q,F,0,s))return q;
 return 10;
}
const want=[[5,108,4],[6,12,5],[8,9,6],[9,1,7],[10,0,10],
            [8,9,7],[9,1,8],[10,0,10],[10,0,10],[10,0,10]];
let i=0;
for(let e=0;e<2;e++)for(let s=0;s<5;s++)
 if(JSON.stringify([...fixed(e,s),adaptive(e,s)])!==JSON.stringify(want[i++]))
  throw Error("budget mismatch");
```
