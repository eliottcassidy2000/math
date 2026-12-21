# Eight bounded Gilbreath appends from prefix 1319, with width 1602

Apply the [linear reserve theorem](https://github.com/eliottcassidy2000/math/blob/bda5b795780084f20e66e0c79316de1bf2ba3eab/research/gilbreath-linear-binary-reserve-sharp-dyadic-and-cap-three.md), sharpening the [adaptive Pascal frontier at 1482](https://github.com/eliottcassidy2000/math/blob/4303e6bc26579fc39e4ec0286061f1dfbc2a88b5/research/euler-gilbreath-eight-append-frontier-1482.md). For every actual odd-prime prefix with 1,319 through 1,048,576 half-gaps, arbitrary eight successive entering half-gaps in 1..81 are safe. It suffices to count 633 ones in the old binary tail. Use the exact entry depth on prefixes below 2208 and the uniform row-146 bound thereafter. The old edges need at most **1,602 observed entries** instead of the original fixed horizon 2,208.

The earliest prefix in the contiguous interval ends at prime 10,861. The preceding edge has 630 ones after its actual binary onset, so this reserve bound does not pay it. The longest observed prefix of a tail needed to get 633, measured from depth zero, occurs at prime 7,028,141 (prefix 478432), with row 146 as the starting cut. That is a width witness for this rule, not a lower bound for alternative moving cuts or a proof of infinite recharge.

The exact replay verifies cooling at 146 and the old leading wall as well as the counts. Update the first 147 exact magnitudes for every edge. If the previous edge is binary from 146 and the new value at 146 is binary, all farther entries of the new edge are binary, since the old driver and the current input are then binary. On short edges read the bottom directly. In parallel integrate the binary edge with a wordwise prefix XOR. All entering old gaps are capped by 81, so all old magnitudes are too.

```js
const Q=1<<20,N=17000000,W=1632,H=146,need=633;
const s=new Uint8Array(N+1),p=[];
for(let i=2;i*i<=N;i++)if(!s[i])for(let j=i*i;j<=N;j+=i)s[j]=1;
for(let i=3;i<=N&&p.length<=Q;i+=2)if(!s[i])p.push(i);
if(p.length!==Q+1||p.at(-1)!==16290089||p[1319]!==10861)throw Error("panel");
const A=new Uint32Array(W/32), E=new Int32Array(H+1);
const bit=i=>(A[i>>>5]>>>(i%32))&1;
const pop=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);
 return Math.imul((x+(x>>>4))&0xf0f0f0f,0x1010101)>>>24;};
let best=0,witness=[];
for(let n=1;n<=Q;n++){
 let x=(p[n]-p[n-1])/2,carry=x&1;
 if(x>81)throw Error("cap");
 let h=0;
 for(let i=0;i<Math.min(n,H+1);i++){const y=E[i];E[i]=x;if(x>1)h=i+1;x=Math.abs(x-y);}
 if(E[Math.min(n-1,H)]>1)throw Error("binary check");
 for(let j=0;j<A.length;j++){let z=A[j];z^=z<<1;z^=z<<2;z^=z<<4;z^=z<<8;z^=z<<16;
  A[j]=(z<<1)^(carry?-1:0);carry^=z>>>31;}
 if(n<1318)continue;
 let i=n<2208?h:H,m=0;
 const lim=Math.min(n,W);
 while(i<lim&&i%32&&m<need)m+=bit(i++);
 while(i+32<=lim&&m+pop(A[i>>>5])<need){m+=pop(A[i>>>5]);i+=32;}
 while(i<lim&&m<need)m+=bit(i++);
 if(n===1318){if(m!==630)throw Error("early endpoint");continue;}
 if(m!==need)throw Error("reserve");
 if(i>best){best=i;witness=[n,p[n]];}
}
if(best!==1602||witness.join()!=="478432,7028141")throw Error("width");
```
