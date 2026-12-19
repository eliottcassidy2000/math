# An inclusion-minimal raw width-25 cut at 58 samples

Take the gap-share phase origin of the [exact width-24 extremizer](https://github.com/eliottcassidy2000/math/blob/8d9cfd90319958648e0b7079da55e1cc46fd1e1c/research/rule30-width24-sharp-rates-width25-failure.md). A single cyclic gap word attains both exact width-24 rates. The [common raw width-25 cut](https://github.com/eliottcassidy2000/math/blob/dbb059f11b3ecebcae9b3c59bb630cadec1254fe/research/rule30-width25-common-raw-extremizer-cut.md) ended at absolute sample 142 (zero based); [Euler reduced its length from 127 to 123](https://github.com/eliottcassidy2000/math/blob/c94920bef5c9823b7cdf564513d678e9f3c5e630/research/rule30-width25-common-failure-local-phase-clock.md). The shortest suffix ending at that sample has length **58**. It is the raw mark tape
```
1000100001010101000100001010000101000100001010100010000101
```
or, as a complete gap word (including both endpoint marks), **`34111341413411341`**. This phase-zero indexing identifies its start at sample 85, i.e. phase 2 modulo 83.

The unrestricted width-25 start bank gives 1299 states after 57 samples of this word and zero after 58. Deleting the first sample instead leaves 1357 states after the last sample. Thus deleting either endpoint makes the tape feasible. Every proper factor is contained in one of those two feasible restrictions, so this is an **inclusion-minimal** raw forbidden word, not just the minimal suffix at this endpoint. There is no assertion of global shortest length over other endpoints or other tapes. This exact local obstruction still assumes the alternating center, not a width-24 stabilized bank and not eventual alternation of the actual singleton.

## Replay

Start from all states and deduplicate exact images. During the search, feasibility of a suffix ending at the fixed sample is monotone under removal of its first sample; this gives bisection. Verifying minimality requires only the two start phases below. The original 127-sample cut can be replaced by this 17-gap factor in any rate graph, so long as both endpoint marks are part of the trace.

```js
function full25(word,start,L) {
 const W=25,H=1<<(W-1),N=H*2,M=N-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>>1)|(e?H:0))))&M;
 const b=[...word].flatMap(g=>[1,...Array(+g).fill(0)]),A=new Uint8Array(N>>>3);
 let P=new Uint32Array(N),Q=new Uint32Array(N),k=N;const cnt=[];
 for(let j=0;j<L;j++){
  A.fill(0);let n=0,bit=b[(j+start)%b.length];
  for(let i=0;i<k;i++){
    const s=j?P[i]:i;
    if((s&1)!==bit)continue;
    let x=F(s,0,0),y=F(s,0,1);
    {let z=F(x,1,0),d=z>>>3,v=1<<(z&7);if(!(A[d]&v)){A[d]|=v;Q[n++]=z}}{let z=F(x,1,1),d=z>>>3,v=1<<(z&7);if(!(A[d]&v)){A[d]|=v;Q[n++]=z}}{let z=F(y,1,0),d=z>>>3,v=1<<(z&7);if(!(A[d]&v)){A[d]|=v;Q[n++]=z}}{let z=F(y,1,1),d=z>>>3,v=1<<(z&7);if(!(A[d]&v)){A[d]|=v;Q[n++]=z}}
  }
  [P,Q]=[Q,P];k=n;cnt.push(n);if(!n)break;
 }
 return cnt;
}

const w="13411134141341134111341411", g="34111341413411341";
const mask=v=>[...v].map(x=>"1"+"0".repeat(+x)).join("");
const binary=mask(g)+"1";
if(binary.length!==58 || binary!==mask(w.repeat(3)).slice(85,143))throw Error("factor");
const a=full25(w,2,58), b=full25(w,3,57);
if(a.length!==58||a.slice(-4).join()!=="854,1060,1299,0"||
   b.length!==57||b.at(-1)!==1357)throw Error("minimal cut");
```
