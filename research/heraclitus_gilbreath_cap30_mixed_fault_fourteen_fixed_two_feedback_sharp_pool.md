# Two late feedback taps solve the mixed-fault cap-30 seam with a sharp 21-depth pool

**FINITE-EXACT**, no repeated physical depth, with one arbitrary false binary reply and one flagged erasure. The target is the normalized 2,048-member cap-30 **seam**, not a gap tape or prime wall. [Littlewood’s one-lie protocol](https://github.com/eliottcassidy2000/math/blob/14f76078ab3ed4faee978c98220d1c68ffe6096b/research/littlewood-gilbreath-cap30-one-feedback-bit-sharp-fifteen-taps.md) fixed the first 14 taps and adapted only its fifteenth. [Shannon’s mixed protocol](https://github.com/eliottcassidy2000/math/blob/0681b0096de3308c1ae7de8351d6bec46773bb29/research/gilbreath-cap30-adaptive-seam-complete-mixed-fault-budgets.md) already achieves the optimal total of 16, with earlier feedback. Here feedback can be postponed to the **last two** taps, including when the erasure was early. The least total physical pool for a protocol with this fixed-prefix architecture is **21**, although an unrestricted feedback protocol is not claimed to need 21. The latest used depth is 126, matching the [mixed cutoff](https://github.com/eliottcassidy2000/math/blob/67e2c2444660b1ef2f4b25ec27b421f6c602baf1/research/gilbreath-cap30-adaptive-one-lie-and-one-erasure-sharp.md).

## Construction

First tap the fixed bank `78,108,110,114,122,124,126,30,46,52,80,84,86,93`. The full available pool is `30,46,52,77,78,80,84,86,93,94,104,106,108,110,112,114,118,120,122,124,126`. The extra depths are a pool, not additional mandatory reads. Enumerate candidates compatible with the first bank, counting a lie only on an unerased depth. Its [14,11] parity check has each nonzero three-bit column twice.

* **No early erasure.** A nonzero syndrome leaves two spent-lie candidates, on the two positions with that syndrome. At least two unused depths distinguish them. Use one, and use a different one if it is erased. A zero syndrome is already decisive.
* **Early erasure, projected syndrome zero.** There is a clean candidate and one spent candidate. Read a separating depth. If the answer points to the clean candidate it must be that candidate; otherwise read a second separator. The lie has now been spent for both candidates that remain possible.
* **Early erasure, nonzero projected syndrome.** There are four spent candidates. Choose an unused depth giving a 2–2 split, then an unused separator for the surviving pair. The pool below certifies those splits directly.

There is no legal protocol of 16 taps with the first 15 nonadaptive: the adversary may erase the last tap, and then the fixed 15 would need to correct one lie on their own, contradicting the [sharp fixed bound 16](https://github.com/eliottcassidy2000/math/blob/bb1c6708e48599c6bfa6bc2d2e9c3f87f237dc98/research/littlewood-gilbreath-wheel128-seam-clean-and-one-lie-read-budgets.md). Thus two late feedback slots are genuinely necessary under the best total budget.

## Why the pool cannot be 20 with only two late slots

Any pool must have distance four: for two codewords differing at at most three available depths, erase one disagreement and split at most two remaining disagreements between the two possible lies. Every transcript of any strategy on that common adversarial reply tape then agrees. The [distance-four census](https://github.com/eliottcassidy2000/math/blob/2ced043012009fbb20fbffd9d4913b997e8b2c02/research/gilbreath-cap30-seam-distance-four-sharp-twenty-taps.md) has exactly 42 multiplicity profiles for the 20-depth pools. Equivalent physical depths with equal masks are interchangeable under a no-reread strategy, provided their multiplicity is preserved. One representative per profile is sufficient.

A putative fixed bank of 14 must have rank 11 after every one-coordinate puncture. Otherwise two honest candidates already require at least six distinct two-bit suffix transcripts (one honest, two with one lie, for each). Thus its parity check has no zero column. If the erased column is s, the projected syndrome-zero hole has one honest candidate and m_s−1 spent candidates, where m_s is the multiplicity of s in the parity check. With two bits left, 3+(m_s−1)≤4, so m_s≤2. There are 14 physical columns and seven nonzero types; each occurs exactly twice.

The replay enumerates all **1,627,920** first-bank subsets across the 42 profiles; only 24 have the required doubled parity check. At an early erasure, its three nonzero quotient syndromes correspond to a pair of parity types whose sum is the erased column type. Each gives four spent candidates. Some such group in every candidate bank has no balanced 2–2 split on the six remaining depths; one bit thereafter cannot resolve a 3–1 split. This rules out a 20-depth pool with a fixed 14-prefix. Larger pools exist and the displayed bank verifies one of size 21. It is convenient to recover the Fano lines from the three-coordinate supports of codewords: one representative of each of three distinct types forms such a support iff their parity columns sum to zero. The code uses exactly this test rather than assuming particular syndrome coordinates.

## Standalone exact replay

It rebuilds physical masks from the gap tape, verifies every first transcript with an ambiguity (129,024 in the witness, with (e=-1) and all fourteen erasure positions), and independently checks the 42 profile lower bound.

```js
const W=[..."12122122111225515212521112212152521511211122121151525111212221211515252555515252555515255551555515555152525555155255515555155555"].map(Number),J=[12,19,31,51,68,77,79,86,103,105,113];
function taps(m){
 let r=W.slice();for(let i=0;i<11;i++)if(m>>i&1){let j=J[i];[r[j],r[j+1]]=[r[j+1],r[j]];}
 let a=4,A=[];for(let t=0;t<=129;t++){
  A.push(a);a=Math.abs(a-6*r[0]);
  r=r.map((x,i)=>Math.abs(x-r[(i+1)%128]));
 }return A;
}
const T=Array.from({length:2048},(_,i)=>taps(i));
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const masks=T[0].map((v,t)=>J.reduce((m,_,i)=>m|(+(T[1<<i][t]!==v)<<i),0));

function verify(M,F,P){
 const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
 const v=(x,t)=>pc(M[t]&x)&1;
 const X=P.filter(t=>!F.includes(t));let tried=0;
 const diff=(C,t)=>v(C[0][0],t)!==v(C[1][0],t);
 for(let e=-1;e<F.length;e++){
  const T=F.filter((_,i)=>i!==e), bins=Array.from({length:1<<T.length},()=>[]);
  for(let x=0;x<2048;x++){
   const w=T.reduce((a,t,i)=>a|(v(x,t)<<i),0);
   bins[w].push([x,0]);for(let j=0;j<T.length;j++)bins[w^(1<<j)].push([x,1]);
  }
  for(const C of bins){
   if(C.length<=1)continue;tried++;
   if(C.length===2){if(X.filter(t=>diff(C,t)).length<2)throw Error("pair");}
   else if(e<0||C.length!==4||C.some(c=>c[1]!==1)||
      !X.some(t=>[0,1].every(b=>{const Y=C.filter(c=>v(c[0],t)===b);
         return Y.length===2&&X.some(w=>w!==t&&diff(Y,w));})))throw Error("quad");
  }
 }
 return tried;
}
function pools20(M){
 const pc=x=>{let a=0;for(;x;x&=x-1)a++;return a;};
 const N=M.flatMap((m,i)=>m?[i]:[]);
 const D=Array.from({length:2047},(_,i)=>N.filter(t=>pc(M[t]&(i+1))%2));
 const P=[...new Set(D.filter(x=>x.length===4).flat())].sort((a,b)=>a-b);
 const free=N.filter(t=>!P.includes(t)), types=[...new Set(free.map(t=>M[t]))];
 const bins=types.map(m=>free.filter(t=>M[t]===m));
 let R=D.map(S=>[4-S.filter(t=>P.includes(t)).length,types.reduce((s,m,i)=>s|(bins[i].some(t=>S.includes(t))<<i),0)]).filter(([d])=>d>0);
 R=R.filter(([d,s],i)=>!R.some(([e,t],j)=>i!==j&&e>=d&&(t&s)===t&&(e>d||s!==t||j<i)));
 const pools=[], z=new Uint8Array(bins.length);
 function profile(i,left){
  if(i===bins.length){
   if(!left&&R.every(([d,s])=>{let x=0;for(let b=s;b;b&=b-1)x+=z[31-Math.clz32(b&-b)];return x>=d;}))
    pools.push(P.concat(bins.flatMap((b,i)=>b.slice(0,z[i]))));
   return;
  }
  for(let j=0;j<=Math.min(left,bins[i].length);j++){z[i]=j;profile(i+1,left-j);}
 }
 profile(0,8);
 return pools;
}
function search(M,pools){
 const pc=x=>{let z=0;for(;x;x&=x-1)z++;return z;};
 const b=(v,t)=>pc(v&M[t])&1;
 let tried=0,perfect=0;
 for(const P of pools){
  const H=Array.from({length:2048},(_,x)=>P.reduce((a,t,i)=>a|(b(x,t)<<i),0));
  const K=(1<<P.length)-1;
  for(let Q=63;Q<=K;){
   const B=K^Q;
   let cover=0,pairs=[],valid=true;
   for(let x=1;x<2048;x++){
    const h=H[x]&B;
    if(!h||(h&(h-1))===0){valid=false;break;}
    const k=h&(h-1);
    if((k&(k-1))===0){
      if(cover&h){valid=false;break;}cover|=h;pairs.push([h,x]);
    }
   }
   if(valid&&cover===B){
     perfect++;
     const D=new Map(H.map((x,i)=>[x&B,i]));const todo=[];
     let valid2=true;
     for(let i=0;i<7&&valid2;i++)for(let j=i+1;j<7&&valid2;j++)for(let k=j+1;k<7&&valid2;k++){
        const [a,da]=pairs[i],[b0,db]=pairs[j],[c,dc]=pairs[k];
        const ai=a&-a,bi=b0&-b0,ci=c&-c;
        if(!D.has(ai|bi|ci))continue;
        for(const [g,h,e] of [[a,b0,c],[a,c,b0],[b0,c,a]])for(let ee=e;ee;ee&=ee-1){
           const er=ee&-ee, x=g&-g, yy=h&-h;
           const X=[0,D.get(g),D.get(x|yy|er),D.get(x|(h^yy)|er)];
           const qs=P.filter((_,u)=>(Q>>u&1)&&X.filter(v=>b(v,P[u])).length===2);
           if(!qs.length){valid2=false;break;}
           todo.push([P[31-Math.clz32(er)],X,qs]);
        }
     }
     if(valid2&&todo.length===42)return{P,F:P.filter((_,i)=>B>>i&1),R:P.filter((_,i)=>Q>>i&1),todo,tried,perfect};
   }
   tried++;
   const a=Q&-Q,c=Q+a;
   Q=(((Q^c)>>>2)/a)|c;
  }
 }
 return {tried,perfect};
}
const F=[78,108,110,114,122,124,126,30,46,52,80,84,86,93], P=[78,94,104,106,108,110,114,118,120,122,124,126,30,46,52,77,80,84,86,93,112];
if(verify(masks,F,P)!==129024)throw Error("transcripts");
const pools=pools20(masks);
if(pools.length!==42)throw Error("pool profiles");
const low=search(masks,pools);
if(low.P||low.tried!==1627920||low.perfect!==24)throw Error(JSON.stringify(low));
```
