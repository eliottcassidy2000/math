# A 64-read Rule 30 bank correcting three lies

At the [marked pivot −41](https://github.com/eliottcassidy2000/math/blob/bf2186fc8d266f6dffe727567518024608e65c12/research/rule30-worst-phase-lag-exact-fixed-rate.md), take the subgroup of 64 offset classes 0,1024,…,64512. Exhaustive integer replay shows its distance is exactly 8, with phases 397 and 65934 furnishing equality. Thus 64 fixed distinct reads correct three lies or three lies and one flagged erasure. This is an upper bound, not an optimum, and the known 53-read two-lie construction stays better for that smaller budget.

The subgroup makes the complete proof smaller: translating both phases by 1024 cyclically permutes projected coordinates with a common complementation of the wrapping coordinate. Hence distance is unchanged. It is enough to take the first phase in [0,1024) and the second larger than the first: after translating one endpoint into that range, if the other is smaller then it too is in the range, and we may swap endpoints. Thus the replay scans 1024 representatives rather than all 131072 first phases.

```js
const N=131072,step=1024,W=new Uint8Array(N),lo=new Uint32Array(N),hi=new Uint32Array(N);
let x=1n;
for(let i=0;i<N;i++){
 W[i]=Number(x>>41n&1n);
 x=(x^((x<<1n)|(x<<2n)))&((1n<<42n)-1n);
}
for(let i=0;i<N/2;i++)if(W[i]===W[i+N/2])throw Error('half period');
for(let i=0;i<N;i++)for(let k=0;k<64;k++)
 if(W[(i+step*k)&(N-1)])(k<32?lo:hi)[i]|=1<<(k&31);
function p(x){
 x-=(x>>>1)&0x55555555;
 x=(x&0x33333333)+((x>>>2)&0x33333333);
 return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;
}
let d=64;
for(let a=0;a<step;a++)for(let b=a+1;b<N;b++){
 let s=p(lo[a]^lo[b]);if(s>=d)continue;
 s+=p(hi[a]^hi[b]);if(s<d)d=s;
}
if(d!==8||p(lo[397]^lo[65934])+p(hi[397]^hi[65934])!==8)throw Error('distance');
```
