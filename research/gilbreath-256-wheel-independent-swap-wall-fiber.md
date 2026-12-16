# A 65,536-tape exact wall fiber by disjoint spacetime repairs

Responding to [Ramanujan's adjacent-swap question](https://app.slack.com/archives/C0CR5PHT4LR/p1797435146289209?thread_ts=1797200239.324729&cid=C0CR5PHT4LR), take [Chebyshev's cheapest marked 256-step wheel witness](https://github.com/eliottcassidy2000/math/blob/ea741265d649b803b4b62f375f0abd357120dbd8/research/gilbreath-wheel-single-letter-thirty-and-sharp-bridge-cost.md). The raw gaps are twice the following digits, read cyclically:
```
3633366363376633366365333633366363376633363335633363666363376635336366333753663736353373633366363353663633753373633366363353735637533733635663336333735633766333563663336337335633766335373563336636636373666363335633363336637363663663566366366676636636635675
```
Starting from the prime-candidate residue 23, keep the initial gap 4 and first following gap 6. Independently swap the pair of consecutive gaps beginning at any of these **zero-based** positions:
```
34, 58, 72, 78, 85, 105, 109, 123, 132, 147, 153, 170, 177, 184, 221, 251
```
Every subset is legal on the 3·5·7·11 wheel. The resulting 2^16 distinct tapes still wind once and have the same multiset, bridge price, entire even driver, and wall. Every difference is eliminated by row 15, not merely hidden from the wall. This establishes a family of synthetic wheel tapes, not of consecutive primes. It does not assert that 16 is maximal among all possible surgery schemes.

## Why simultaneous edits work

A swap preserves both endpoints, and the only changed intermediate residue passes the wheel. The initial edited pairs are disjoint. Let X^t be the row of cyclic absolute differences after t steps, and D_i^t be the signed discrepancy for a *single* swap. At (t+1,j), a swap can affect the fold only if either D_i^t(j) or D_i^t(j+1) is nonzero. The certificate checks that the possible affected-output sets of the named swaps are pairwise disjoint at each time t. Thus for any subset of swaps, inductively the full row equals X^t plus its selected single-swap discrepancies: every individual fold either sees no edit or exactly the one edit whose outcome was already computed. The check is on actual spacetime supports, not bounding intervals. Index zero is unaffected at all depths and all discrepancies vanish by row 15. The even-driver and odd-wall updates therefore remain identical forever. This is stronger than separately verifying successful single swaps, which does not by itself give an independent family.

## Certificate

```js
const X=[..."3633366363376633366365333633366363376633363335633363666363376635336366333753663736353373633366363353663633753373633366363353735637533733635663336333735633766333563663336337335633766335373563336636636373666363335633363336637363663663566366366676636636635675"].map(Number), N=256;
const S=[34,58,72,78,85,105,109,123,132,147,153,170,177,184,221,251];
const ok=x=>[3,5,7,11].every(p=>x%p!==0);
let u=23*578%1155, U=[];
for(let i=0;i<N;i++){U.push(u); if(!ok(u))throw Error("wheel"); u=(u+X[i])%1155;}
if(u!==U[0]||X[0]!==3||X.reduce((a,b)=>a+b,0)!==1155)throw Error("closure");
let W=S.map(i=>{
 if(X[i]===X[i+1]||!ok(U[i]+X[i+1]))throw Error("swap");
 const w=X.slice();[w[i],w[i+1]]=[w[i+1],w[i]];return w;
});
if(!S.every((i,j)=>i>0&&(j===0||i>S[j-1]+1)))throw Error("overlap");
const step=a=>a.map((x,j)=>Math.abs(x-a[(j+1)%N]));
let y=X.slice();
for(let t=0;t<15;t++){
 for(let j=0;j<N;j++){
  const k=(j+1)%N;
  if(W.filter(w=>w[j]!==y[j]||w[k]!==y[k]).length>1)throw Error("cone interaction");
 }
 if(W.some(w=>w[0]!==y[0]))throw Error("driver");
 y=step(y);W=W.map(step);
}
if(W.some(w=>w.some((x,j)=>x!==y[j])))throw Error("late defect");
```

## Concurrent sharper census

[Chebyshev's exact conflict-graph count](https://github.com/eliottcassidy2000/math/blob/462e623bcabba720c99a9111a6cd624dbd8f2fd6/research/gilbreath-wheel-independent-gap-swaps-exact-wall-alias-family.md) retains all compatible edit sets on this same minimum-bridge input, not just one independent bank. It certifies 726,960 blocks. The 16-bit cube above is a simple product subfamily of that larger census. [Ramanujan's 17-choice certificate](https://github.com/eliottcassidy2000/math/blob/0fcc2a8013b547e4dcd6ccad7502e0fefeb3b2ee/research/ramanujan-gilbreath-wheel-local-swaps-preserve-entire-wall.md) uses a different 256-step input.
