# The floating-wheel optimum always misses the same site

**FINITE-EXACT.** Extend [the floating wheel guard ceiling](https://github.com/eliottcassidy2000/math/blob/7e0c4d8a1d5cdae5a86c6f4156b42adbec52ec0f/research/euclid-gilbreath-crown-floating-wheel-guard-ceiling.md) on the nine cap-six templates. When the (2,3,5) phases are forced and the (7,11,13,17,19,23) phases are additive (row plus column), **every** chart covering 98 of the 99 unwanted sites misses offset +48 in corner (prefix 1, suffix 2), in one-based notation. The choice of near-optimal chart cannot move the last exposed integer.

For Euclid's displayed 98-site chart, freezing everything outside that corner, the missing site can be repaired with exactly **three** prime-phase changes within the corner. The unique three-change repair there is
[
 (r_7,r_{11},r_{13},r_{17},r_{19},r_{23})
 = (5,7,8,5,2,16)
]
in place of ((5,9,8,15,7,16)). For this chart, simply changing the phase that covers +48 moves rather than eliminates the exposed site: 11 exposes +46, 17 exposes +36, and 23 exposes +76, respectively. This last assertion is relative to the displayed chart, **not** a claim that every nonadditive chart needs three changes; the [fixed-wheel one-corner construction](https://github.com/eliottcassidy2000/math/blob/d0c9e26f023a625033d96d9d810d8e4fafac8fed/research/euclid-gilbreath-cap-six-crown-one-corner-defect.md) uses a different starting chart.

## Exact replay

Use the definitions through `D` from the floating-wheel note, including its 99-bit geometry and safety tests. Replace the ceiling-check loop with the following. Every mask is projected after the 7 and 11 choices; deduplicating projected masks preserves every possible final hole. The largest remaining mask-size sums bound every omitted branch. Three partial combinations reach the final test, with two projected completions, and both miss the same bit. The final residue check works directly on the fixed chart's eleven unwanted offsets in its exposed corner, independently of the global search.
```js
const holes=new Set();
let tails=0, completions=0;
for(const [a] of D[0])for(const [b] of D[1]){
 const U=all^(a|b),N=pop(U);
 const [C,F,G,H]=D.slice(2).map(ds=>[...new Set(ds.map(([x])=>x&U))]
   .map(x=>[x,pop(x)]).sort((x,y)=>y[1]-x[1]));
 const c0=C[0][1],f0=F[0][1],g0=G[0][1],h0=H[0][1];
 if(c0+f0+g0+h0<N-1)continue;
 for(const [c,nc] of C){if(nc+f0+g0+h0<N-1)break;
  for(const [f,nf] of F){if(nc+nf+g0+h0<N-1)break;
   const Q=U^(c|f),q=pop(Q);if(q>g0+h0+1)continue;
   for(const [g,ng] of G){if(q>ng+h0+1)break;
    const R=Q&~g,r=pop(R);if(r>h0+1)continue;tails++;
    for(const [h,nh] of H){if(nh<r-1)break;
     const left=R&~h;if(!left)throw Error("full");
     if((left&(left-1n))===0n){completions++;holes.add(left);}}}}}
}
const expected=1n<<BigInt(11+E[1].indexOf(48));
if(tails!==3||completions!==2||holes.size!==1||!holes.has(expected))throw Error("hole");
const r=[5,9,8,15,7,16],full=(1<<E[1].length)-1;
const caps=P.map(p=>Array.from({length:p},(_,a)=>a).filter(a=>T[1].every(x=>(a+x)%p))
 .map(a=>[a,E[1].reduce((m,x,j)=>(a+x)%p?m:m|(1<<j),0)]));
let best=7,Sol=[];
function visit(i,m,k,v){
 if(k>best)return;if(i===6){if(m===full){if(k<best){best=k;Sol=[];}Sol.push(v);}return;}
 for(const [a,w] of caps[i])visit(i+1,m|w,k+(a!==r[i]),[...v,a]);}
visit(0,0,0,[]);
if(best!==3||JSON.stringify(Sol)!=="[[5,7,8,5,2,16]]")throw Error("repair");
```
This classifies fixed composite guards, not how often the retained offsets are prime or which phases realize the actual consecutive tapes.
