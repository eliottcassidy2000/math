# Five forced wheel windows have independent prices at cutoff 28

**FINITE-EXACT.** The fixed 527→622 wheel-1155 frame has the same marked state and half-span 625 as [the span-30 frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/fe5a9ce49bd930b8f429fb1bf6a15c2a7eaf5164/concepts/marked-path-jet-comparison/gilbreath-wheel1155-primitive-span30-jumps.md). Work at cutoff 28. A window price multiplies every primitive transition with those *physical endpoints*, regardless of which marked state or local alternative count it has. Ordinary moves and any other windows are unpriced.

| Window | Gain when enabled, at its ordinary price | Threshold multiplier | Number of optimum skeletons multiplies by this when forbidden |
| --- | ---: | ---: | ---: |
| 235–256 | 4/3 | 3/4 | 16 |
| 340–361 | 4/3 | 3/4 | 3 |
| 277–295 | 2 | 1/2 | 9 |
| 382–400 | 4/3 | 3/4 | 9 |
| 492–520 | 3/2 | 2/3 | 54 |

These five columns act independently across **all 32 inclusion masks**. With all five forbidden the maximum is 31,850,496. With ordinary prices it is 226,492,416, attained by 2,469,035,520,000 marked skeletons. At cutoff 21 the four listed quaternary windows are forced, and at 28 the extra 492–520 ternary window is forced too.

For arbitrary nonnegative multipliers t_j, the exact maximum is `31,850,496 × ∏ max(1, t_j / threshold_j)`. This reduces the simultaneous pricing problem to five independent comparisons. At an equality threshold, the tied counts add independently. The unequal penalties at the two span-18 four-way windows show why a shared raw template is not enough to infer the price of closing a seam.

## Certificate

Run the [forward/backward max-product audit](https://github.com/eliottcassidy2000/math/blob/7b867b3e32cc051f8dd6e7e938a3f78fe770a000/research/lagrange-gilbreath-wheel1155-optimal-primitive-skeleton-forced-spans.md) with the primitive generator allowed to span 30. For a mask F, delete every primitive edge whose window is in F. The 32 runs give, exactly,
```
V(F) = 226492416 × ∏_(j in F) threshold_j
N(F) = 2469035520000 × ∏_(j in F) count_multiplier_j .
```
Every threshold is strictly below 1. Thus after forbidding F an optimum must include every remaining distinguished window: if it missed j, its value would also be attainable with F∪{j} forbidden, which is strictly worse. So the forbidden-mask optimum is also the optimum conditioned on *exactly* that inclusion mask, with no ambiguity from different states in a window. Pricing rescales each exact inclusion mask uniformly, as each window can be used at most once. Taking the maximum now factors.

This is a property of fixed-state skeletons, not the total fiber of a fourth-row observation or a statement about consecutive primes.

```js
// Start with Euler's literal primitive generator, with both limits raised to 30.
function audit(K,forbid=[]){
 const D=Array.from({length:626},()=>new Map),R=Array.from({length:626},()=>new Map),G=new Map;
 for(const a of P)if(a.to-a.from<=K&&!forbid.includes(a.from+':'+a.to)){let i=id.get(a.start.join());if(!G.has(i))G.set(i,[]);G.get(i).push(a);}
 const step=(i,fn)=>{for(let a of T[i])for(let j of a)fn(j,S[j][1],1,null);
 for(let a of G.get(i)||[])fn(id.get(a.end.join()),a.to-a.from,a.paths.length,a);};
 function init(p,E,s,k){if(k===4){D[s].set(id.get([p,...E].join()),[1n,1n]);return;}
  for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!(q%3&&q%5&&q%7&&q%11))continue;let A=[g],x=g;for(let y of E)A.push(x=Math.abs(x-y));init(q,A,s+g,k+1);}
 }init(527,[],0,0);
 function put(Q,j,v,n){let o=Q.get(j);if(!o||v>o[0])Q.set(j,[v,n]);else if(v===o[0])o[1]+=n;}
 for(let s=0;s<625;s++)for(let [i,[v,n]] of D[s])step(i,(j,u,f)=>{if(s+u<=625)put(D[s+u],j,v*BigInt(f),n);});
 let best=0n,num=0n;for(let [i,[v,n]] of D[625]){R[625].set(i,[1n,1n]);if(v>best){best=v;num=n;}else if(v===best)num+=n;}
 let critical=new Map,instances=[];
 for(let s=624;s>=0;s--)for(let [i,[v,n]] of D[s])step(i,(j,u,f,a)=>{
   if(s+u>625)return;
   let q=R[s+u].get(j);if(!q)return;const w=q[0]*BigInt(f);put(R[s],i,w,q[1]);
   if(a&&v*w===best){let label=[a.from,a.to,f].join(":");critical.set(label,(critical.get(label)??0n)+n*q[1]);instances.push([label,String(n*q[1])]);}
 });
 const man=[...critical].filter(([,n])=>n===num).map(x=>x[0]).sort();
 const f4=[...critical].filter(([k])=>k.endsWith(":4")).map(([k,v])=>[k,v.toString()]);
 return {K,best:String(best),num:String(num),man,f4,critical:critical.size,instances:instances.length};
}
const F=["235:256","340:361","277:295","382:400","492:520"];
const ratios=[[3n,4n],[3n,4n],[1n,2n],[3n,4n],[2n,3n]];
const count=[16n,3n,9n,9n,54n];
for(let u=0;u<32;u++){
 let a=226492416n,b=1n,c=2469035520000n;
 const f=F.filter((_,j)=>{if(!((u>>j)&1))return false;
  a*=ratios[j][0];b*=ratios[j][1];c*=count[j];return true;});
 const r=audit(28,f);
 if(BigInt(r.best)*b!==a||BigInt(r.num)!==c)throw Error("mask "+u);
}
```
