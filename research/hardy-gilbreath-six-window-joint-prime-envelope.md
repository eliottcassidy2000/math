# One branch register must survive every prime: six Gilbreath windows

This extends [Littlewood's minimal mod-19 cover](https://github.com/eliottcassidy2000/math/blob/4543ade907b3d041afcde0851f40983858ec05e2/research/littlewood-gilbreath-wheel1155-six-window-minimal-mod19-obstruction.md) using a shared branch register. Keep the wheel-1155 frame with root 527 and physical endpoints 0,1250; the six local windows and branch lists are unchanged. No bridging tapes or earlier histories are imposed here. A tuple chooses one listed path in each retained window. An envelope is a Cartesian product of path lists whose *union* of retained offsets, including endpoints, is admissible at every prime.

**The full six windows already fail at the pair 13 and 17.** With all windows present, the only allowed root phase at 13 is 12 and at 17 is 11. At 340–361, mod 13 requires one of `335424,353424`, whereas mod 17 requires one of `515424,533424`. The CRT phases coexist but their branch supports do not. Neither prime alone excludes every tuple. This is earlier than 19 in increasing-prime order, and does not require carrier geometry.

| Omitted window | First empty cumulative prime | Individually admissible tuples | Largest common envelope | Number of largest envelopes |
|---|---:|---:|---:|---:|
| none | 17 | 0 | 0 | 0 |
| 112–151 | none | 96 | 96 | 1 |
| 235–256 | none | 288 | 96 | 2 |
| 277–295 | 17 | 0 | 0 | 0 |
| 340–361 | 19 | 0 | 0 | 0 |
| 382–400 | 17 | 0 | 0 | 0 |
| 492–520 | 17 | 0 | 0 | 0 |

In the omitted-235 case all five inclusion-maximal envelopes have branch-mask vectors `[63,12,3,12,36]`, `[42,12,3,8,27]`, `[63,5,15,12,32]`, `[42,5,15,8,24]`, `[63,5,12,12,8]`. Bit j refers to the j-th path, starting at zero, in the archived order. Counts of tuples and of a common envelope are separate: taking the union of individually admissible tuples need not give a common root phase.

**Arithmetic tensor translation.** At a prime p each root phase specifies a rank-one Boolean mask on the product of the local path registers. The admissible tensor is the entrywise AND across p of the per-prime OR of those masks. The CRT combines the phases *after* multiplying on the same path registers. Treating each prime as if it had a private copy of the path register replaces this intersection with unrelated existential projections, exactly the failed gluing. Intersection distributes over union, so keep inclusion-maximal product masks after each contraction: a discarded mask can never recover under subsequent AND. There are only 63 offsets in the complete union; all primes above that are automatic and the original wheel primes pass by construction.

This is an exact finite local divisibility test, not a weakened count of the old maximizing packings or a certificate of any consecutive-prime occurrence. Next test: retain actual intervening marked states and pricing, to learn what is lost when exactly one of the two admissible windows is exchanged.

## Stand-alone replay

```js
const A=[{"from":112,"paths":["35154335424","35154515424","35334335424","35334515424","53334335424","53334515424"]},{"from":235,"paths":["335424","353424","515424","533424"]},{"from":277,"paths":["33534","35334","51534","53334"]},{"from":340,"paths":["335424","353424","515424","533424"]},{"from":382,"paths":["33534","35334","51534","53334"]},{"from":492,"paths":["15433354","15433534","15451534","33433354","33433534","33451534"]}];
const B=A.map(({from,paths})=>paths.map(w=>{let s=2*from;return [s,...[...w].map(g=>s+=2*Number(g))]}));
const N=new Set([0,1250,...B.flat(2)]).size;
const primes=Array.from({length:N-12},(_,i)=>i+13).filter(p=>{
 for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;
});
const full=L=>(1<<L.length)-1, pop=m=>m?1+pop(m&(m-1)):0;
const contained=(u,v)=>u.every((w,i)=>(w&v[i])===w);
const checks=[];
for(let omit=-1;omit<B.length;omit++){
 const C=B.filter((_,i)=>i!==omit);
 let frontier=[C.map(full)],stop=0;
 for(let p of primes){
  const unique=new Map();
  for(let r=1;r<p;r++){
   if(!( (r+1250)%p))continue;
   const m=C.map(L=>L.reduce((a,w,j)=>a|(+w.every(v=>(v+r)%p!==0)<<j),0));
   for(let u of frontier){
    const q=u.map((v,i)=>v&m[i]);if(q.every(Boolean))unique.set(q.join(),q);
   }
  }
  const L=[...unique.values()];
  frontier=L.filter((u,i)=>!L.some((v,j)=>i!==j&&contained(u,v)));
  if(!frontier.length){stop=p;break;}
 }
 let tuples=0;
 function visit(i,P){
  if(i===C.length){
   if(primes.every(p=>new Set(P.map(v=>v%p)).size<p))tuples++;
   return;
  }
  for(let w of C[i])visit(i+1,P.concat(w));
 }
 visit(0,[0,1250]);
 const size=u=>u.reduce((v,w)=>v*pop(w),1);
 const max=Math.max(0,...frontier.map(size));
 checks.push([stop,frontier.length,tuples,max,frontier.filter(u=>size(u)===max).length]);
}
if(N!==63||JSON.stringify(checks)!=="[[17,0,0,0,0],[0,1,96,96,1],[0,5,288,96,2],[17,0,0,0,0],[19,0,0,0,0],[17,0,0,0,0],[17,0,0,0,0]]")throw Error(JSON.stringify(checks));
```
