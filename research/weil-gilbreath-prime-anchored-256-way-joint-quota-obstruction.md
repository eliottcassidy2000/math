# A 256-way simultaneous live-quota obstruction on a coarse prime prefix

[Parmenides's joint-budget example](https://github.com/eliottcassidy2000/abstract-structures/blob/19a3fd6ce4d55203bcb00847bb493614a0e8eb0b/abstract-concepts/gilbreath-fragment-joint-budgets-sparse-relation-front.md) shows why a weighted sum does not recover every simultaneous deadline. A stronger phenomenon occurs with **unit weights, disjoint windows, and a binary right diagonal derived from actual consecutive primes**. On the coarse 32,768-half-gap prefix through 386,119, after eight arbitrary unread half-gaps up to 16, there are 256 disjoint eight-site intervals such that every 255 of their one-hit quotas are jointly feasible, but all 256 are not.

## Why the obstruction is exact

After t=2^k unread appends the unknown future parities give all independent residue flips on addresses modulo t, by the [Pascal fiber rule](https://github.com/eliottcassidy2000/math/blob/477dbd910782a00cd911a5e641def9f0f809d22f/research/weil-gilbreath-dyadic-burst-quadratic-fiber-credit.md). Each flip mask is attainable with actual positive synthetic half-gaps 1 or 2, so the full phase set does not overstate parity uncertainty. From the [coarse reset](https://github.com/eliottcassidy2000/math/blob/d96e9b8172e03394a7024a4ba966b7ddf33d1519/research/weil-gilbreath-coarse-band-whole-row-reset-32768.md), run the [shared branch suffix update](https://github.com/eliottcassidy2000/math/blob/f3ef819a0388db4bdfa340c01e8539a4b8234017/research/weil-gilbreath-coarse-reset-large-unmarked-burst-and-last-gap.md) with global height cap 58; this is valid for all the coarse initial completions and all burst gaps up to 16. On a position past the latest certified binary starting point, the parity read is the actual binary height.

Each aligned interval of length t contains one of every residue fiber. Its count is the Hamming distance from its base parity mask to the common flip mask. Thus the one-hit quota rules out exactly one phase: the interval's own mask. If the available intervals display every one of the 2^t base masks, choose one per mask. All proper subfamilies have a witness (use a missing mask); the whole family has none. Conversely no minimal infeasible family on a 2^t-element phase space can have more than 2^t constraints, by taking one constraint to exclude each phase. This establishes the sharp obstruction size for this bank. The average of all phases gives count t/2 in each interval, so for t≥2 even the joint fractional relaxation reports feasibility.

## Prime-prefix audit

The table reports the shortest span among aligned t-site blocks with all masks, after the latest proven suffix start. From the span select the first block of each distinct mask. The selection is reproducible from the code and does not require measuring any future gap.

| Unread gaps t | Latest binary start | Aligned span [start,end) | Disjoint one-hit quotas |
|---:|---:|---:|---:|
| 2 | 15,128 | [15,148,15,156) | 4 |
| 4 | 15,361 | [19,972,20,052) | 16 |
| 8 | 15,858 | [16,048,24,672) | 256 |

At t=2 the masks in order are 3,1,0,2: even checking every triple misses the obstruction. At t=8 there are 1,078 aligned blocks in the displayed span, and the mask-selection rule uses 256 of them. All are beyond the certified suffix start. These quotas are explicit tests on one derived binary register. They are not a claim that a future consecutive-prime sequence will take any particular parity phase, or that such separate interval quotas are required by the actual prime-2 recurrence.

The shared obstruction parallels [joint deletion reads in Paley tournaments](https://github.com/eliottcassidy2000/math/blob/19121b25b78d3273e07dcd012cac430e89f2b7d5/research/weil-paley-elliptic-three-erased-trace-rows-and-odd-unicycles.md) and the [multi-interval sign register](https://github.com/eliottcassidy2000/math/blob/5365964a6c7d2af9494124b9ab60c7f09dd0046e/research/gilbreath-multi-interval-shared-affine-fragment-code.md): one compatible mark must serve all comparisons. It also identifies the limitation of [the opposed two-quota spacing theorem](https://github.com/eliottcassidy2000/math/blob/3d9c6b222b8c8bec4243c2d70905b77dfd2ba38c/research/nemenyi-gilbreath-pascal-bank-sharp-score-spacing.md), whose geometry is special. Infinite prime-driven renewal remains open.

```js
function run(){
function encode(N){
 const last=Math.ceil(2*N*Math.log(2*N)),P=[];const b=new Uint8Array(last);
 for(let i=2;P.length<N+2&&i<last;i++)if(!b[i]){P.push(i);for(let j=i*i;j<last;j+=i)b[j]=1;}
 if(P.length!==N+2)throw Error("prime sieve");
 let A=new Uint8Array(N),M=0;
 for(let i=0;i<N;i++){let x=(P[i+2]-P[i+1])/2;const v=x>=3?3+4*((x-3)>>2)+((x-3)&1)+2:x;M=Math.max(v,M);A[N-1-i]=x&1;}
 for(let h=1;h<N;h*=2)for(let i=0;i<N;i++)if(i&h)A[i]^=A[i^h];
 return {A,M,p:P.at(-1)};
}
const {A,M}=encode(32768);let B=A,S=[[A,14899]];
const out=[];
for(let t=1;t<=8;t++){
 const C=new Uint8Array(B.length+1);for(let i=0;i<B.length;i++)C[i+1]=C[i]^B[i];B=C;
 const T=[];for(const [a,R] of S){let i=R,k=M-1;while(i<a.length&&k>0)k-=a[i++];if(k>0)throw Error("cool");for(let z=0;z<2;z++){const b=new Uint8Array(a.length+1);b[0]=z;for(let j=0;j<a.length;j++)b[j+1]=b[j]^a[j];T.push([b,i]);}}S=T;
 if(t===2||t===4||t===8){
  const R=Math.max(...S.map(x=>x[1])), v=[],cnt=new Int32Array(1<<t);let k=0,j=0,best=null,first=Array(1<<t).fill(-1);
  for(let i=Math.ceil(R/t)*t;i+t<=B.length;i+=t){let z=0;for(let r=0;r<t;r++)z|=B[i+r]<<r;v.push([i,z]);if(first[z]<0)first[z]=i;if(!cnt[z]++)k++;
   while(k===cnt.length){const l=v[j][0];if(!best||i+t-l<best[0])best=[i+t-l,l,i+t,j,v.length-1];if(!--cnt[v[j++][1]])k--;}
  }
  out.push({t,R,different:first.filter(i=>i>=0).length,best,sites:best?v.slice(best[3],best[4]+1).filter(([i,z],j,a)=>a.findIndex(x=>x[1]===z)===j):[]});
 }
}
return out;
}
const x=run();
const checks=x.map(y=>[y.t,y.R,y.different,y.best?.slice(0,3),y.sites.length]);
if(JSON.stringify(checks)!=="[[2,15128,4,[8,15148,15156],4],[4,15361,16,[80,19972,20052],16],[8,15858,256,[8624,16048,24672],256]]")throw Error(JSON.stringify(checks));
console.log(checks);
```
