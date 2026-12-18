# No 59-read three-opposite-pair trade from the dyadic Rule 30 bank

The [60-read puncture optimum](https://github.com/eliottcassidy2000/math/blob/189f8eefd6241bda66cf41f25d634b3cac5b658a/research/rule30-dyadic-bank-exact-60-read-puncture.md) suggests removing three opposite pairs from the 64-read parent, then inserting one arbitrary outside read. The complete search rules out this entire class. This is not a general 59-read lower bound, or even a prohibition on all six-deletion trades.

There are 465 rooted choices of the three opposite pairs modulo the subgroup rotations. Of these, 321 do not immediately drop a pair below distance six; no inserted offset repairs any of the 321. At least eight critical comparisons arise, counted with the relevant phase translations. An instructive false witness is deleting pairs at indices 0,4,16 modulo 32 and inserting offset 3: it passes the critical check on the first 32 rotations but fails on the other half. The puncture is invariant under a 32-index rotation; its repair generally is not. An inserted class from inside the original parent cannot work either, since this would be a 59-read puncture.

Replay checks all parent pairs at distance ≤12 up to the subgroup action; higher distances remain ≥7 after deleting six positions. Representatives can be shifted by N/2 without altering any comparison. Both opposite translations in the repair checks must be retained.

```js
const N=131072,W=new Uint8Array(N),A=new Uint32Array(N),B=new Uint32Array(N);let x=1n;
for(let i=0;i<N;i++){
 W[i]=Number(x>>41n&1n);x=(x^((x<<1n)|(x<<2n)))&((1n<<42n)-1n);
}
for(let i=0;i<N/2;i++)if(W[i]===W[i+N/2])throw Error('half period');
for(let i=0;i<N;i++)for(let k=0;k<64;k++)
 if(W[(i+1024*k)&(N-1)])(k<32?A:B)[i]|=1<<(k&31);
function pop(x){
 x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);
 return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;
}

const H=N/2,T=[];
for(let i=0;i<1024;i++)for(let j=i+1;j<N;j++){
 const a=A[i]^A[j],b=B[i]^B[j];let d=pop(a);
 if(d>12)continue;d+=pop(b);
 if(d<=12)T.push([i,j,a,b,d]);
}
let eligible=0,min=Infinity;
for(let u=1;u<32;u++)for(let v=u+1;v<32;v++){
 const m=1|(1<<u)|(1<<v),C=[];let bad=false;
 for(const [i,j,a,b,d] of T){
  let t=m;
  for(let k=0;k<32;k++,t=(t>>>1)|(t<<31)){
   const z=d-pop(a&t)-pop(b&t);
   if(z<6){bad=true;break;}
   if(z===6)for(const r of [0,32768])
    C.push([(i+1024*k+r)&(N-1),(j+1024*k+r)&(N-1)]);
  }
  if(bad)break;
 }
 if(bad)continue;
 eligible++;min=Math.min(min,C.length);
 for(let t=1;t<H;t++)if(t%1024&&C.every(([i,j])=>W[(i+t)&(N-1)]!==W[(j+t)&(N-1)]))
  throw Error('59-read witness '+[u,v,t]);
}
if(T.length!==250||eligible!==321||min!==8)throw Error('census');
```
