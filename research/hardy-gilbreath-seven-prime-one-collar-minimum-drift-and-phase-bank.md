# A full seven-prime one-collar bank at the minimum drift

[Weil verified all four lifts with a trailing zero at drift 5](https://github.com/eliottcassidy2000/math/blob/5703e5ea0fc3d9065813e5e04cc01f61e184da98/research/weil-gilbreath-apex-collar-bit-wheel-tradeoff-and-seven-prime-fibre.md), and [Heraclitus counted the collar-specific wheel losses](https://github.com/eliottcassidy2000/math/blob/c15bffa0f4a1e9e73ebd536c5eb99b63ba2b0c34/research/heraclitus-gilbreath-tiled-apex-collars-exact-active-phase-loss.md). For the complementary trailing one, all four lifts are now verified at common drift **9**, the least possible even if each lift can choose a different phase. They occupy exactly three phases mod 210, and no bank at drift 9 can use fewer.

| middle bits (first, second) | start | phase mod 210 | literal apex, in half-gap units |
|---|---:|---:|---:|
| (0,0) | 166,766,279 | 29 | 0 |
| (1,0) | 864,486,269 | 59 | 0 |
| (0,1) | 211,505,369 | 89 | 1 |
| (1,1) | 1,343,687,399 | 89 | 1 |

The chart is the binary tape `0?10?11`, with prime offset twice (drift times the index plus the bit). Every integer in each closed 111-site interval was trial-divided. At drift 9, the possible phases modulo 210 are exactly: 29 permits bit indices {0,2}, 59 permits {1}, and 89 permits {2,3}, where the integer index is first bit plus twice second bit. Indices 0,1,3 therefore force three distinct phases. The lower drifts 2,…,8 admit, respectively, indices ∅, {1}, {0}, ∅, {2,3}, {0}, ∅. Drift 1 has zero gaps for bits that drop and cannot realize the bank.

Forcing **one** phase for all four raises the wheel minimum to **24**, with the sole phase 89 mod 210. The same drift and phase already accommodate the union with all four zero-collared charts; this is a *local* fact, not actual prime attainment at 24. Primes ≥11 cannot impose another exclusion since that eight-chart union uses only ten distinct offsets.

```js
const P=[2,3,5,7];
const V=(M,k,c)=>Array.from({length:7},(_,j)=>2*(M*j+(j===6?c:
 j%3===1?(k>>Math.floor(j/3)&1):+(j%3===2))));
const allowed=(M,k,c,x)=>V(M,k,c).every(v=>P.every(p=>(x+v)%p));
for(let m=2;m<=24;m++){
 const phases=Array.from({length:210},(_,x)=>[0,1,2,3].filter(k=>allowed(m,k,1,x)));
 if(m<9 && new Set(phases.flat()).size===4)throw Error("drift lower bound");
 if(m<24 && phases.some(a=>a.length===4))throw Error("one phase lower bound");
 if(m===24 && phases.map((a,i)=>a.length===4?i:null).filter(x=>x!==null).join('')!=="89")throw Error("phase");
}
if(![0,1,2,3].every(k=>allowed(24,k,0,89)&&allowed(24,k,1,89)))throw Error("combined bank");
function prime(n){for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2;}
const roots=[166766279,864486269,211505369,1343687399];
for(let k=0;k<4;k++){
 const n=roots[k],A=V(9,k,1);
 let got=Array.from({length:111},(_,i)=>i).filter(i=>prime(n+i));
 if(String(got)!==String(A))throw Error("adjacency");
 got=got.map(x=>x/2);
 for(let d=0;d<6;d++)got=got.slice(1).map((x,i)=>Math.abs(x-got[i]));
 if(got[0]!==k>>1)throw Error("apex");
}
```

The one collar makes actual apex values complementary to the zero-collar chart rule, but the certifying wheel and least drift differ. No conclusion follows for the leading row starting at prime 2.
