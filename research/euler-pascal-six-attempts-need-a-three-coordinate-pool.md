# Pairwise XORs cannot match the six-query pooled budget, even across the seam

Use the same twelve starting-row coordinates and 299 low-toggle alternatives as the [fixed interval census](https://github.com/eliottcassidy2000/math/blob/2ab29681c2a6723d45fd8b2b1cce6182d43a3da2/research/gilbreath-pascal-rise-clock-one-error-minimum-eight-probes.md). With one silently wrong reply and distinct queries, if every probe reads the XOR of one or two named input coordinates, the sharp adaptive budget is **seven**, even allowing arbitrary distance and cross-window pairing. The matching upper bound is [Gauss's seven-query strategy](https://github.com/eliottcassidy2000/math/blob/7a46ce16e4aabaff36c6860041647cd458f55224/research/gauss-gilbreath-four-toggle-adaptive-pooled-noise.md), which happens to stay within the two windows.

Thus breaking the spatial barrier alone does not produce a six-query strategy: any six-query protocol with distinct input-parity probes, if feasible, must use at least one probe mixing **three or more input coordinates**. This does not assert a six-query distinct strategy under that enlarged alphabet; the [sharp pooled six-query result with rereads](https://github.com/eliottcassidy2000/math/blob/7b98f0154f5054bf4a8cc68606a7307f50390a1a/research/hadamard-gilbreath-pascal-pooled-adaptive-exact-griesmer.md) uses a different constraint.

## Proof by exhaustive marked state gluing

Generate all 78 pools of weight 1 or 2. As before, a bad state survives if it disagrees with the reported answers at most once. The states with no disagreements and one disagreement are retained separately. When the reference has a lie left, demand both continuations; otherwise a reference-disagreeing reply rejects immediately. Every useful name can be tried once.

```js
const pop=x=>x?1+pop(x&(x-1)):0;
const P=y=>Array.from({length:12},(_,i)=>{let v=0;
 for(let j=i;;j=(j-1)&i){v^=y>>j&1;if(!j)break;}
 return v<<i;
}).reduce((a,b)=>a|b,0);
const X=Array.from({length:4096},(_,i)=>i).filter(i=>pop(i)<4).map(i=>P(i)^P(2062));
const F=(1n<<299n)-1n,E=[],memo=new Set;
for(let m=1;m<4096;m++)if(pop(m)<=2){
 let h=0n;
 X.forEach((x,i)=>{if(pop(x&m)%2)h|=1n<<BigInt(i)});
 E.push({m,h,u:1n<<BigInt(E.length)});
}
function f(B,C,a,U,b){
 if(!(B|C))return true;
 if(b<=a+(B?1:0))return false;
 const k=[B,C,a,U,b].join();if(memo.has(k))return false;
 let Q=E.filter(q=>!(q.u&U)&&(q.h&(B|C)));
 if(!a&&!B){
  let best=null;
  for(let j=0;j<299;j++)if(C>>BigInt(j)&1n){
   const z=Q.filter(q=>q.h>>BigInt(j)&1n);
   if(!best||best.length>z.length)best=z;
   if(best.length<=1)break;
  }
  Q=best??[];
 }
 for(let {h,u} of Q){
  let V=U|u;
  if(!f(B&~h,(C&~h)|(B&h),a,V,b-1))continue;
  if(a&&!f(B&h,(C&h)|(B&~h),0,V,b-1))continue;
  return true;
 }
 memo.add(k);return false;
}
if(E.length!==78||f(F,0n,1,0n,6)||memo.size!==80356)throw Error("pair budget");
```

The two-state resource cutoff is valid because a surviving bad tape and the reference can allocate their remaining lies over each later distinguishing answer; if there are too few possible reports, a common transcript is unavoidable. Once both lie budgets are spent, an ordinary set cover can be reordered to eliminate any chosen witness first. The fixture is a finite parity readout, not a raw-prime certificate.
