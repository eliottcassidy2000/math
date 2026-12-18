# No two-for-one shortening of the periodic 48-read bank

The [48-read bank](https://github.com/eliottcassidy2000/math/blob/cc9d8628f5c41a55ab510950c0ccd9cdbde53dcb/research/rule30-dyadic-48-fixed-offsets-two-lies.md) consists of grid positions 1024j with j not divisible by four. Its rotational symmetry reduces two-delete/one-insert shortening tests to 138 rooted deletion pairs. Exactly 32 avoid an immediate distance-five veto; none permits one inserted offset. This is a search of one 48-bank neighborhood, not a 48-read lower bound.

To reduce the phase pairs, translate one endpoint into [0,4096) by multiples of 4096. Simultaneous translation rotates the 48 read slots by three, with common complementation of the wrapping slots so disagreement does not change. Every pair of distance ≤6 collides in one of seven disjoint blocks; the bucket census gives 91 reduced pairs (1456 with their translated occurrences, including duplicates). Retain the phase names when rotating, since insertion depends on those names. Translation likewise normalizes one deleted slot into the first three; if the other then precedes it, it is also in the first three and can be named first.

```js
const N=131072,H=N/2,W=new Uint8Array(N),A=new Uint32Array(N),B=new Uint32Array(N);
let x=1n;
for(let i=0;i<N;i++){
 W[i]=Number(x>>41n&1n);x=(x^((x<<1n)|(x<<2n)))&((1n<<42n)-1n);
}
const S=Array.from({length:64},(_,j)=>j).filter(j=>j%4);
for(let i=0;i<N;i++)for(let k=0;k<48;k++)
 if(W[(i+1024*S[k])&(N-1)])(k<32?A:B)[i]|=1<<(k&31);
function p(x){
 x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);
 return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;
}
const D=new Map();
for(let k=0;k<7;k++){
 const a=Math.floor(48*k/7),b=Math.floor(48*(k+1)/7);
 const head=new Int32Array(1<<(b-a)).fill(-1),next=new Int32Array(N);
 for(let i=N-1;i>=0;i--){
  let z=a>=32?B[i]>>>(a-32):b<=32?A[i]>>>a:(A[i]>>>a)|(B[i]<<(32-a));
  z&=(1<<(b-a))-1;
  if(i<4096)for(let j=head[z];j>=0;j=next[j]){
   const l=A[i]^A[j],r=B[i]^B[j],d=p(l)+p(r);
   if(d<5)throw Error('parent');
   if(d<=6)D.set(i*N+j,[i,j,l,r,d]);
  }
  next[i]=head[z];head[z]=i;
 }
}
const T=[];
for(const [i,j,l,r,d] of D.values())for(let g=0;g<16;g++){
 let a=0,b=0;
 for(let k=0;k<48;k++)if(((k<32?l:r)>>>(k&31))&1){
  const z=(k-3*g+48)%48;if(z<32)a|=1<<z;else b|=1<<(z-32);
 }
 T.push([(i+4096*g)&(N-1),(j+4096*g)&(N-1),a,b,d]);
}
const old=new Set(S.map(v=>v*1024));
const bit=(r,k)=>((k<32?r[2]:r[3])>>>(k&31))&1;
let eligible=0,min=Infinity;
for(let a=0;a<3;a++)for(let b=a+1;b<48;b++){
 const C=[];let bad=false;
 for(const r of T){
  const h=r[4]-bit(r,a)-bit(r,b);if(h<4){bad=true;break;}
  if(h===4)C.push(r);
 }
 if(bad)continue;
 eligible++;min=Math.min(min,C.length);
 for(let t=0;t<H;t++)if(!old.has(t)&&C.every(([i,j])=>W[(i+t)&(N-1)]!==W[(j+t)&(N-1)]))
  throw Error('47-read witness');
}
if(D.size!==91||T.length!==1456||eligible!==32||min!==54)throw Error('census');
```
Inserting one of the deleted offsets would be a pure single deletion. This cannot work either: the distance-five pair supports jointly hit each old coordinate (this can be checked by ORing the distance-five masks in the replay). In particular no repeated-equivalent probe is used as a repair.
