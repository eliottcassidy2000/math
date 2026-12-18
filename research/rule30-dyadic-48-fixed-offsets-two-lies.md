# A 48-read fixed Rule 30 bank correcting two lies

A simple periodic puncture beats the [53-read fixed two-lie bank](rule30-two-lie-53-fixed-offsets.md). In the [64-read dyadic parent](https://github.com/eliottcassidy2000/math/blob/78493dba2247507c25e622b06b67e5d657bdde5d/research/rule30-64-dyadic-bank-three-lies.md), keep physical offsets
```
1024j,   0≤j<64,   j not divisible by 4.
```
There are **48** distinct half-period classes, of exact minimum distance five. It corrects two arbitrary wrong replies; the global fixed optimum is not asserted. The [26-read adaptive optimum](https://github.com/eliottcassidy2000/math/blob/4f8dd90323ce669323883ff6f61e53ed2eaef4b9/research/rule30-two-lie-adaptive-26-fixed-54.md) is unaffected.

**Verification.** Translating both phases by 1024 rotates their parent disagreement mask, irrespective of the common complementation of the wrapping bit. Take a normalized first phase below 1024 and consider larger second phases. It suffices to check four rotations for this particular puncture, since the deleted subset is a class modulo four. In each 32-bit word, the four possible omitted residue masks are 0x11111111 shifted by 0,1,2,3 positions. Parent distances above 21 automatically retain distance at least six after sixteen deletions. The exact replay checked 547230 normalized close pairs for all four possible rotations, with no distance below five. The normalized pair (28,65565) has parent distance nine and retains five after omitting residue one. Translating both phases by 1024 gives an actual witness (1052,66589) in the claimed bank.

~~~js
const result=(()=>{
const N=131072, step=1024,W=new Uint8Array(N),lo=new Uint32Array(N),hi=new Uint32Array(N);
let x=1n;
for(let i=0;i<N;i++){W[i]=Number(x>>41n&1n);x=(x^((x<<1n)|(x<<2n)))&((1n<<42n)-1n);}
for(let i=0;i<N/2;i++)if(W[i]===W[i+N/2])throw Error("half-period");
for(let a=0;a<N;a++)for(let j=0;j<64;j++)if(W[(a+step*j)&(N-1)])(j<32?lo:hi)[a]|=1<<(j&31);
function pc(x){x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
let min=64,base=null,near=0;const bad=[];
for(let a=0;a<step;a++)for(let b=a+1;b<N;b++){
 const l=lo[a]^lo[b],h=hi[a]^hi[b];let d=pc(l);if(d>21)continue;d+=pc(h);
 if(d>21)continue;near++;
 for(let j=0;j<4;j++){
  const m=0x11111111<<j,v=d-pc(l&m)-pc(h&m);
  if(v<min){min=v;base=[a,b,j,d];}
  if(v<5)bad.push([a,b,j,d,v]);
 }
}
return {min,base,near,bad:bad.slice(0,30),errors:bad.length};
})();
if(result.min!==5||result.near!==547230||result.errors!==0)throw Error(JSON.stringify(result));
console.log(result);
~~~

This construction uses a coset geometry rather than a local trade near the 53-read bank. It is a simple case of the marked seam principle: preserve a residue family with exact named coordinate masks, not an unlabelled distance total.
