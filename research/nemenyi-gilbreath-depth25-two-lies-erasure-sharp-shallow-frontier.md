# One announced erasure added to the depth-25 two-error frontier

On the [128 actual consecutive-prime phase lanes](https://github.com/eliottcassidy2000/math/blob/cb39126bca1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md), allow at most two wrong parity reports and one announced erased attempt. The exact adaptive budgets are **16 through depth 26** on the full fifteen-cell lane, and **15 through depth 27**, even on only the first nine cells of the base lane. Both width thresholds are sharp. Report errors refer to independent named observation attempts, not faults in the prime inputs; no cell is reread.

## Upper and lower boundaries

The two-row opening for 16 attempts is (25,3), (25,4), (25,6), (26,1), (26,2), (26,6), (26,7). The three-row opening for 15 attempts is (25,1), (25,2), (25,4), (25,5), (26,0), (26,6), (26,7). Both are noiseless bases, with a possible one-dimensional kernel if a prefix answer is erased. Choose any word matching the nonerased reports, translate by it, and use the continuation for that erasure location (or no prefix erasure). Translation does not spend or reset the fault budget. The replay uses a zero fill for the missing coordinate only to select the origin and never counts that fill as a report.

Erasing the first attempt leaves the original two-error budget of [15 on two rows](https://github.com/eliottcassidy2000/math/blob/4611d015c06f94c693c9b96590c78e0a60298af5/research/nemenyi-gilbreath-depth26-two-lie-optimal-fifteen.md) or [14 on three rows](https://github.com/eliottcassidy2000/math/blob/17fa8c15abb5eec6cd920cfd08c927442b2d3c28/research/nemenyi-gilbreath-depth25-two-lie-optimal-depth27.md), proving sharpness. [The full first-two-row menu](https://github.com/eliottcassidy2000/math/blob/5d7eef2dfed34c20acbd2f675ecb8f45f82fe1fb/research/euler-gilbreath-two-row-lane-all-distance-staircase.md) has distance at most four on all narrower lanes (for width below one full period, use inclusion in width eight). [The first-three-row menu](https://github.com/eliottcassidy2000/math/blob/365187ec35edd1d2918d198e91d4a6ff2503f850/research/lagrange-gilbreath-three-row-exact-physical-width-distance.md) has distance five at width eight. A pair differing on no more than five sites can share a corrupted transcript by assigning one difference to erasure and the remainder to two disagreements per word. This also obstructs adaptive policies.

## Erasure-aware replay

Keep the three discrepancy layers and a bit indicating whether an erasure remains. A reported 0 or 1 updates the layers normally; an erasure only removes the cell, charges one attempt and clears the bit. Check all legal branches. With k steps and an erasure still available, the comparison uses the ordinary two-error transcript bound at k−1, since an erasure may be forced immediately. The replay tests all 265,344 two-row and 219,008 three-row choices of state, wrong reports and erasure. This recovers parity only, not height or the leading wall.

```js
function solve(L,H,q,limit=500000){
 const pc32=x=>{x>>>=0;x-=((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24};
 const pc=x=>pc32(Number(x&0xffffffffn))+pc32(Number((x>>32n)&0xffffffffn))+pc32(Number((x>>64n)&0xffffffffn))+pc32(Number(x>>96n));
 const B=[Array.from({length:L},(_,i)=>[1,2,4,8,16,32,64,127][i%8])];
 for(let r=0;r<H;r++)B.push(B[r].slice(1).map((x,i)=>x^B[r][i]));
 const Q=B.flatMap((row,r)=>row.map((c,i)=>({r,i,c}))).filter(t=>t.c);
 const masks=Q.map(t=>Array.from({length:128},(_,a)=>a).reduce((m,a)=>m|((BigInt(pc32(a&t.c)&1))<<BigInt(a)),0n));
 const slots=Q.map((_,i)=>1n<<BigInt(i));
 const memo=new Map(), bin=t=>t*(t-1)/2;
 const W=(z,o,t,k)=>pc(z)*(1+k+bin(k))+pc(o)*(1+k)+pc(t);
 const children=(z,o,t,m)=>[[z&~m,(o&~m)|(z&m),(t&~m)|(o&m)],[z&m,(o&m)|(z&~m),(t&m)|(o&~m)]];
 let calls=0;
 function rec(z,o,t,A,k,e){
  if(++calls>limit)throw Error("limit");
  const p=z|o|t;if(!(p&(p-1n)))return true;
  if(k<=e||W(z,o,t,k-e)>2**(k-e))return false;
  const key=[z,o,t,A,k,e].join();
  if(memo.has(key))return memo.get(key)>=0;
  let opts=[],seen=new Set();
  for(let i=0;i<Q.length;i++)if(A&slots[i]){
   const m=masks[i];if(seen.has(m))continue;seen.add(m);
   const C=children(z,o,t,m), w=C.map(v=>W(...v,k-1-e)), max=Math.max(...w);
   if(max<=2**(k-1-e))opts.push({C,i,max,w});
  }
  opts.sort((a,b)=>a.max-b.max||a.i-b.i);
  for(const op of opts){
   const A1=A^slots[op.i], [i,j]=op.w[0]>=op.w[1]?[0,1]:[1,0];
   if(rec(...op.C[i],A1,k-1,e)&&rec(...op.C[j],A1,k-1,e)&&(!e||rec(z,o,t,A1,k-1,0))){memo.set(key,op.i);return true;}
  }
  memo.set(key,-1);return false;
 }

 const A=(1n<<BigInt(Q.length))-1n,F=(1n<<128n)-1n;
 const ini=(P)=>{let z=F,o=0n,t=0n,R=A;
  for(const i of P){[z,o,t]=children(z,o,t,masks[i])[0];R^=slots[i];}
  return [z,o,t,R,q-P.length];
 };



 const P0=H===1?[[0,3],[0,4],[0,6],[1,1],[1,2],[1,6],[1,7]]
                  :[[0,1],[0,2],[0,4],[0,5],[1,0],[1,6],[1,7]];
 const P=P0.map(([r,i])=>Q.findIndex(t=>t.r===r&&t.i===i));
 const pre=[];
 for(let er=-1;er<7;er++){
  let z=F,o=0n,t=0n,R=A;
  for(let j=0;j<7;j++){
   if(er!==j)[z,o,t]=children(z,o,t,masks[P[j]])[0];
   R^=slots[P[j]];
  }
  pre.push([z,o,t,R,q-7,+(er<0)]);
  if(!rec(...pre.at(-1)))throw Error("missing tree "+er);
 }
 const encode=x=>P.reduce((m,i,j)=>m+((pc32(x&Q[i].c)&1)<<j),0), inverse=Array(128).fill(-1);
 for(let x=0;x<128;x++){const v=encode(x);if(inverse[v]!==-1)throw Error("dependent prefix");inverse[v]=x;}
 let checks=0;
 for(let x=0;x<128;x++)for(let er=0;er<=q;er++)
 for(let a=0;a<=q;a++)for(let b=a+1;b<=q+1;b++){
  if(a>0&&b===q+1)continue;
  if(er>0&&(a===er||b===er))continue;
  let v=encode(x);
  for(let j=1;j<=7;j++)if(j===a||j===b)v^=1<<(j-1);
  if(er>=1&&er<=7)v&=~(1<<(er-1));
  const y=x^inverse[v];
  let [z,o,t,R,k,e]=pre[er>=1&&er<=7?er:0];
  while(pc(z|o|t)>1){
   const i=memo.get([z,o,t,R,k,e].join()), n=q+1-k;
   if(i===undefined||i<0||!(R&slots[i]))throw Error("invalid policy");
   if(n===er){if(!e)throw Error("unexpected erasure");e=0;}
   else {
    const bit=(pc32(y&Q[i].c)&1)^+(n===a||n===b);
    [z,o,t]=children(z,o,t,masks[i])[bit];
   }
   R^=slots[i];k--;
  }
  if((z|o|t)!==(1n<<BigInt(y)))throw Error("incorrect reconstruction");
  checks++;
 }
 return {L,H,q,checks,calls,states:memo.size};
}
const a=solve(15,1,16), b=solve(9,2,15);
if(a.checks!==265344||b.checks!==219008)throw Error("replay");
console.log(a,b);
```
