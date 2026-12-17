# Actual first-drop pairs through one billion: global short spans 156 and 168

With the same controls as the [100-million census](https://github.com/eliottcassidy2000/math/blob/021896c80cca6ccf10a8ad18c333d1244458c576/research/weil-gilbreath-actual-first-drop-pairs-minimum-through-100-million.md), the shortest physical spans for pairs whose last prime is at most 10^9 are **156 at one, two, or three bits**, and **168 at four bits**. The census keeps every actual intervening prime. Both minimizing physical tapes are unique at this cap. The concurrent [long-window scan](https://github.com/eliottcassidy2000/math/blob/8cb18ce905f60e695e7dc3e54653c0f82112f13e/research/gilbreath-actual-first-drop-span-billion-156-and-15610.md) supplies the separate five-bit minimum 15,610.

## New literal witness at span 156

The two windows start at 155646703 and 155646793. Their half-gap words are (2,6,15,7,3) and (2,6,7,15,3). The left-edge traces are (2,4,5,4,1) and (2,4,3,4,1), first dropping at depths 3 and 2. The full valuation triangles agree, and the transferred 8 is divisible by 8, not 16. The sole bridge half-gap is 12, containing no intervening prime. Trial division checks the entire supporting interval:
```
155646703,155646707,155646719,155646749,155646763,155646769,155646793,155646797,155646809,155646823,155646853,155646859
```
At four bits the 168 witness remains the one starting at 69074561 and 69074651, with first drops 3 and 4.

## Why the minima are global within the cap

The sieve replay checks **every** pair with start separation 3 through 30 positions among the 50,847,533 odd primes. Separations one and two cannot pass the [positive-drop overlap test](https://github.com/eliottcassidy2000/math/blob/4aae3828dd828b30e397e149210be68c5b35006b/research/gilbreath-maximal-overlap-five-gap-first-drop-controls.md). The short scan gives 87,095 endpoint matches; 4,476 of these have equal sum and nonzero transfer; 1,968 have even transfer; 51 preserve the full valuation triangle, and just **eight** have distinct positive first drops at depths at least two. They occur at separations 6,7,17,22,23,30 with counts 1,1,2,1,1,2. None of those eight preserves five bits.

A separate wheel closes **all unscanned larger separations for any potential improvement**. In any inclusive integer interval of span 166, at most 36 integers avoid divisibility by the primes through 17. This follows by sliding once through the primorial 510510. If the first prime is greater than 17, separation d implies d+6 prime sites and therefore d≤30 for span ≤166. For first primes ≤17, a separate scan through 185 checks every possible short span, with no hit. Since any span between odd primes is even, a strict improvement on 168 is at most 166. Thus the larger separations cannot deliver a smaller span at any of the four precisions. For uniqueness at equality, the same wheel gives at most 37 sites at span 168, so only separation 31 remains. Its exact scan yields 3,141 endpoint matches, 170 equal-sum nonzero transfers, 76 even transfers, and zero full valuation matches. Of the eight original hits, only the named separation-six and separation-seven tapes have span at most 168. This is an effective finite proof, not a prime-tuple density or leading-column argument.

## Replay

```js
const scan=(N,shifts)=>{
 let bp=[];for(let i=3;i*i<=N;i+=2)if(bp.every(p=>i%p))bp.push(i);
 const block=1<<20, P=new Float64Array(64), G=new Int32Array(64), out=shifts.map(()=>({top:0,sum:0,even:0,full:0,hit:0,best:{}}));let j=-1,prev=0;
 const val=n=>n===0?99:31-Math.clz32(n&-n);
 const tri=(a)=>{let u=[],v=[],d=0;while(a.length){if(u.length&&!d&&a[0]<u.at(-1))d=u.length;u.push(a[0]);v.push(...a.map(val));a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}return {u,v:v.join(),d}};
 for(let a=3;a<=N;a+=2*block){
 const m=Math.min(block,1+Math.floor((N-a)/2)),A=new Uint8Array(m), hi=a+2*(m-1);
 for(const p of bp){if(p*p>hi)break;let x=Math.max(p*p,Math.ceil(a/p)*p);if(x%2===0)x+=p;for(let i=(x-a)/2;i<m;i+=p)A[i]=1;}
 for(let i=0;i<m;i++)if(!A[i]){
  const x=a+2*i;P[++j&63]=x;G[j&63]=(x-prev)/2;prev=x;
  const k=j-4;if(k<=0||G[(k+1)&63]<2*G[k&63])continue;
  for(let ix=0;ix<shifts.length;ix++){
   const d=shifts[ix],l=k-d;if(l<=0)continue;
   if(G[l&63]!==G[k&63]||G[(l+1)&63]!==G[(k+1)&63]||G[(l+4)&63]!==G[(k+4)&63])continue;
   const o=out[ix];o.top++;
   const delta=G[(l+2)&63]-G[(k+2)&63];if(!delta||G[(k+3)&63]-G[(l+3)&63]!==delta)continue;
   o.sum++;if(delta%2)continue;o.even++;
   const B=Array.from({length:5},(_,t)=>G[(l+t)&63]),C=Array.from({length:5},(_,t)=>G[(k+t)&63]),U=tri(B),V=tri(C);
   if(U.v!==V.v)continue;o.full++;
   if(U.d<2||V.d<2||U.d===V.d||!U.u[U.d]||!V.u[V.d])continue;o.hit++;
   const t=val(Math.abs(delta)),p=P[(l-1)&63],width=x-p;
   for(let s=1;s<=t;s++)if(!o.best[s]||o.best[s].width>width)o.best[s]={p,x,width,B,C,ds:[U.d,V.d],t,jump:x-P[(k-1)&63],P:Array.from({length:d+6},(_,i)=>P[(l-1+i)&63])};
  }
 }
 }
 return {N,odd:j+1,out,shifts};
};
const range=Array.from({length:28},(_,i)=>i+3),r=scan(1e9,range);
const keys=["top","sum","even","full","hit"];
if(keys.map(k=>r.out.reduce((a,b)=>a+b[k],0)).join()!=="87095,4476,1968,51,8"||r.odd!==50847533)throw Error("scan");
const mins=[1,2,3,4].map(s=>Math.min(...r.out.map(x=>x.best[s]?.width??Infinity)));
if(mins.join()!=="156,156,156,168")throw Error("minima");
const ps=[2,3,5,7,11,13,17],K=ps.reduce((a,b)=>a*b,1),A=new Uint8Array(K+169);
for(const p of ps)for(let j=0;j<A.length;j+=p)A[j]=1;
let z=0,k=0;for(let i=0;i<=166;i++)z+=1-A[i];
for(let j=0;j<K;j++){k=Math.max(k,z);z+=A[j]-A[j+167];}
if(k!==36||scan(185,Array.from({length:50},(_,i)=>i+3)).out.some(x=>x.hit))throw Error("fence");
```

The equality check reuses `scan(1e9,[31])` and the same wheel loop with 168 in place of 166; the respective certified outputs are `[3141,170,76,0,0]` and 37.
