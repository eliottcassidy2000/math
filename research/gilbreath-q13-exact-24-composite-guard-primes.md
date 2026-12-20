# Exactly 24 guard primes for the extremal q=13 Gilbreath template

For the [16 marked offsets at q=13](https://github.com/eliottcassidy2000/math/blob/b40bbbf8858225a7424115f208a8987edcb61d7e/research/gauss-gilbreath-q13-small-explicit-consecutive-template-guard.md), the minimum number of distinct guard primes is **24**, allowing arbitrary prime sizes. The previous certificate used 26 primes through 109. This one uses only primes up to 97 and has a 35-digit modulus. It does not claim that 97 is the smallest largest prime, or that actual consecutive primes realize the pattern.

Marked offsets:
```
0 28 58 60 64 96 130 136 144 180 214 220 228 264 298 304
```
Take the starting residue x modulo M below, together with the safe classes [p,r] of offsets divisible by p after translation:
```
M = 25905258021859757581495529745300630
x = 1158345083951493988088589606748963
[[2,1],[3,2],[5,2],[7,6],[11,10],[13,9],[17,12],[19,10],[23,16],[29,7],[31,9],[37,18],[47,12],[83,30],[67,16],[41,24],[43,27],[61,17],[79,10],[97,4],[59,7],[53,31],[73,15],[71,67]]
```
The 24 primes are distinct, every one of the 289 unmarked offsets is covered, and all 16 marks are spared. The marked linear forms on this progression stay admissible as in Gauss's note. Their simultaneous primality still requires Dickson or an independent argument.

## Why 23 guards cannot work, even with arbitrarily large primes

A guard with at most 23 primes must contain the four canonical classes at 2,3,5,7. To see this, fix the subset C of those classes actually used and, on its uncovered spots, sum the largest 23-|C| separate per-prime capacities among primes >=11. For 14 of the 15 proper subsets, that sum is smaller than the number of uncovered spots. The only tie is C={2,3,5}: 66 spots and nominal capacity 66. Equality forces capacity seven at both 11 and 13. The unique size-seven class at 13 hits both 10 and 244; the two size-seven classes at 11 hit 10 and 244 respectively. Thus the coverage cannot be disjoint and the tie fails.

With the four canonical classes present, 53 spots remain. Only ten primes (11,13,17,19,23,29,31,37,41,43) have a safe class hitting at least three of these spots. This is an exact finite check through 304: any larger prime hits at most one. Scan the ten primes in order. Fix a class if it covers at least three positions not already covered by this scan; defer any other class. For each chosen class keep its *new* coverage minus two. Every deferred class then covers at most two remaining spots, including those whose original class had size greater than two. A budget of 19 noncanonical primes needs total excess at least 53-2*19=15. The code enumerates the 135 possible rich selections with this much excess, using the sum of current per-prime marginal maxima as an upper bound. For each selection, cover the remaining spots by disjoint pairs with distinct as-yet-unused prime labels; unmatched spots can each use a fresh prime, which is the most generous possible singleton rule. The paired budget is exact: with N remaining spots and R slots it permits at most 2R-N singleton spots. All 135 branches fail in 319 matching calls.

Archive parallels: [the prime-wheel interval union](https://github.com/eliottcassidy2000/math/blob/1b386e70dd7eafa26f342569f8fb2956333d0ff0/research/gilbreath-five-unit-all-wheel-constant-interval-compiler.md) keeps an actual marked absence; [the thirteen-wheel overlap bound](https://github.com/eliottcassidy2000/math/blob/23701cc2fe947ab11f8b168e3f2cea5a05d07edb/research/gilbreath-thirteen-wheel-capacity-196-joint-shadow-surplus.md) motivates charging excess only to new positions; [the named residue-chart flow test](https://github.com/eliottcassidy2000/math/blob/c98b6dd338a59878760f19682743cd0d457abd3d/research/shannon-bsd-residue-tree-greedy-two-chart-flow-three-chart-matching.md) explains why separate pair counts cannot replace a matching that retains the prime labels.

## Runnable certificate

```js
const A=new Set([0,28,58,60,64,96,130,136,144,180,214,220,228,264,298,304]);
const P0=[[2,1],[3,2],[5,2],[7,6]];
for(const [p,r] of P0){
 const occupied=new Set([...A].map(a=>a%p));
 if(occupied.size!==p-1||occupied.has(r))throw Error("not unique");
}
const X=Array.from({length:305},(_,i)=>i).filter(i=>!A.has(i)&&!P0.some(([p,r])=>i%p===r));
const P=[11,13,17,19,23,29,31,37,41,43];const m32=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24};const pop=x=>m32(Number(x&0xffffffffn))+m32(Number(x>>32n));const B=P.map(p=>{const bad=new Set([...A].map(a=>a%p)),M=new Map;X.forEach((x,i)=>{if(!bad.has(x%p))M.set(x%p,(M.get(x%p)||0n)|(1n<<BigInt(i)))});return [...M].filter(([r,z])=>pop(z)>=3).map(([r,z])=>({p,r,z}));});
const PP=Array.from({length:295},(_,i)=>i+11).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;});const OO=PP.map(p=>{const bad=new Set([...A].map(a=>a%p)),M=new Map;X.forEach((x,i)=>{if(!bad.has(x%p))M.set(x%p,(M.get(x%p)||0n)|(1n<<BigInt(i)))});return [...M].filter(([r,z])=>pop(z)>=2).map(([r,z])=>({p,r,z}));}).flat();
const q13G=[[2,1],[3,2],[5,2],[7,6],[11,10],[13,9],[17,12],[19,10],[23,16],[29,7],[31,9],[37,18],[47,12],[83,30],[67,16],[41,24],[43,27],[61,17],[79,10],[97,4],[59,7],[53,31],[73,15],[71,67]];
const q13x=1158345083951493988088589606748963n,q13M=25905258021859757581495529745300630n;
if(q13G.length!==24||new Set(q13G.map(([p])=>p)).size!==24||q13G.reduce((n,[p])=>n*BigInt(p),1n)!==q13M)throw Error("guard size");
for(const [p,r] of q13G)if((q13x+BigInt(r))%BigInt(p))throw Error("CRT");
for(let u=0;u<=304;u++)if(q13G.some(([p,r])=>u%p===r)===A.has(u))throw Error("cover");
function capacity(X,p){
 const bad=new Set([...A].map(a=>a%p)),C=new Map();
 for(const x of X)if(!bad.has(x%p)){const r=x%p;if(!C.has(r))C.set(r,[]);C.get(r).push(x);}
 return [...C.values()];
}
for(let mask=0;mask<15;mask++){
 const C=P0.filter((_,i)=>mask>>i&1),U=Array.from({length:305},(_,i)=>i).filter(i=>!A.has(i)&&!C.some(([p,r])=>i%p===r));
 const H=PP.map(p=>[p,Math.max(0,...capacity(U,p).map(z=>z.length))]).sort((a,b)=>b[1]-a[1]);
 const B=H.slice(0,23-C.length).reduce((n,[,v])=>n+v,0);
 if(mask!==7){if(B>=U.length)throw Error("small-wheel capacity");}
 else {
  const X11=capacity(U,11).filter(v=>v.length===7),X13=capacity(U,13).filter(v=>v.length===7);
  if(B!==66||U.length!==66||H[0].join()!=="11,7"||H[1].join()!=="13,7"||H[2][1]>=7||H[23-C.length-1][1]<1||X11.length!==2||X13.length!==1||X11.some(v=>!v.some(a=>X13[0].includes(a))))throw Error("forced overlap");
 }
}
if(PP.filter(p=>capacity(X,p).some(z=>z.length>=3)).join()!==B.map(o=>o[0].p).join())throw Error("rich-prime list");
const full=(1n<<53n)-1n;let nodes=0,count=0, minP=999, bestW=[];

function ex(i,used,score,S){
 nodes++;if(i>=B.length){if(score>=15){count++;accept(used,S);}return;}
 let cap=score;for(let j=i;j<B.length;j++)cap+=Math.max(0,...B[j].map(o=>pop(o.z&~used)-2));if(cap<15)return;
 let Z=B[i].map(o=>[o,pop(o.z&~used)-2]).filter(o=>o[1]>0).sort((x,y)=>y[1]-x[1]);
 for(const [o,w] of Z){ex(i+1,used|o.z,score+w,[...S,[o.p,o.r]]);}ex(i+1,used,score,S);
}
let paths=0;function accept(used,S){
 const U=full&~used,taken=new Set(S.map(x=>x[0])), O=OO.filter(o=>!taken.has(o.p)&&pop(o.z&U)>=2).flatMap(o=>{
   const z=o.z&U,B=[];for(let i=z;i;i&=i-1n)for(let j=i&(i-1n);j;j&=j-1n)B.push({...o,z:(i&-i)|(j&-j)});return B;
 });
 const start=Math.max(...taken),N=pop(U),R=19-S.length,skip=2*R-N; if(skip<0)return;
 function go(mask,cap,T,skips){
  paths++;if(!mask){if(cap<minP){minP=cap;bestW=[...S,...T,...skips.map((x,i)=>[[307,311,313][i],x])];}return;}
  let best=null,pivot=0n;
  for(let z=mask;z;z&=z-1n){const f=z&-z,A=O.filter(o=>o.p<minP&&!taken.has(o.p)&&(o.z&f)&&(o.z&mask)===o.z);if(!best||A.length<best.length){best=A;pivot=f;}}
  best.sort((a,b)=>a.p-b.p);
  for(const o of best){const C=Math.max(cap,o.p);if(C>=minP)continue;taken.add(o.p);go(mask&~o.z,C,[...T,[o.p,o.r]],skips);taken.delete(o.p);}
  if(skips.length<skip)go(mask&~pivot,Math.max(cap,313),T,[...skips,X[pivot.toString(2).length-1]]);
 }
 go(U,start,[],[]);
}
ex(0,0n,0,[]);
if( X.length!==53 || count!==135 || nodes!==1473 || paths!==319 || bestW.length)throw Error("lower bound replay");```
