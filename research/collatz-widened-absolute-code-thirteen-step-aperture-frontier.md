# Exact fractional aperture frontier of the widened 30-wrap absolute code

In the widened centered 30-wrap model, let k be the allowed maximum first-occurrence phase in units of 1/242. The squared limiting aperture is k/242 in units of the least order. The exact fractional optimum cell count per unit of distance is the thirteen-step function below. Every row is attained **physically on both rails for every distance divisible by its listed witness denominator**, using the [simultaneous widened factorization](https://github.com/eliottcassidy2000/math/blob/cc92495b2625b30efad844b0b20e0a7cf62932d5/research/collatz-widened-centered-all-supports-square-root-lift.md). The aperture is an infimum as roots tend to infinity; for each fixed target and positive tolerance the construction uses a sufficiently widened chart. The fractional result does not settle all integer rounding cases or any fixed-stock board.

In particular the minimum aperture at **40h cells and distance 8h** is **sqrt(3024/121)** times the square root of the least order, smaller than the [first 40-cell witness](https://github.com/eliottcassidy2000/math/blob/d7d29a4b663f4019cee1c9282b6c16bc4b82c178/research/heraclitus_collatz_widened_aperture_three_extra_reads_20261216.md). The prior phase, 5616/242, needs at least (31/6)d cells. At distance 24h it reaches 124h cells exactly, using a still smaller crop. For comparison the full optimum 37h at distance 8h needs the established phase 336/11.

| First k | Cells per distance | Witness distance |
|--:|--:|--:|
| 792 | 10 | 1 |
| 2016 | 19/2 | 2 |
| 2376 | 9 | 2 |
| 2772 | 17/2 | 2 |
| 3168 | 8 | 2 |
| 3432 | 15/2 | 2 |
| 3872 | 7 | 2 |
| 4158 | 13/2 | 2 |
| 4752 | 6 | 2 |
| 5082 | 11/2 | 2 |
| 5616 | 31/6 | 6 |
| 6048 | 5 | 4 |
| 7392 | 37/8 | 8 |

Below k=792 the tenth singleton direction has no read. Between the listed phases, the indicated value stays constant until the next breakpoint. The normalized radius is a square root of phase, not the phase itself.

## Certificate

At each breakpoint an integer primal P attains distance d. At the last phase before the *next* breakpoint, a nonnegative integer dual W charges every available mask at most e and has sum of weights e·|P|/d. This proves the lower bound on the entire plateau without relying on a numerical optimizer. The palette comes from nested same-center strips: at phase jρ_i, take successive prefixes of the decreasing wrap-index list. For caps on real products the lower statement applies to limiting radii strictly below the next phase. The widened factorization produces any finite list of copies chosen in the open strip at each mask's first occurrence; it never rereads a product.

```js
const ratios=[[1,1],[21,11],[26,11],[27,22],[126,121],[156,121],[216,121],[336,121],[16,11],[36,11]];
const phases=new Map(), first=new Map();
for(let i=0;i<10;i++)for(let j=1;j<=30;j++){
 const [a,b]=ratios[i],k=242*j*a/b;
 if(!Number.isInteger(k))throw Error("phase scale");
 if(k>=31*242)continue;
 if(!phases.has(k))phases.set(k,[]);
 phases.get(k).push([i,j]);
}
for(const k of [...phases.keys()].sort((a,b)=>a-b)){
 let m=0;for(const [i] of phases.get(k).sort((a,b)=>b[1]-a[1])){
  m|=1<<i;if(!first.has(m))first.set(m,k);
 }
}
const p=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
const sum=B=>B.reduce((s,r)=>s+r[1],0),cut=(a,B)=>B.reduce((s,[v,n])=>s+n*p(a&v),0);
const checks=[[792,792,1,[[1,1],[2,1],[16,1],[8,1],[256,1],[4,1],[32,1],[64,1],[128,1],[512,1]],1,[[1,1],[2,1],[16,1],[8,1],[256,1],[4,1],[32,1],[64,1],[128,1],[512,1]]],[2016,2016,2,[[1,2],[2,2],[16,1],[8,2],[256,2],[4,2],[32,2],[144,1],[64,2],[128,1],[512,2]],2,[[1,2],[2,2],[16,1],[8,2],[256,2],[4,2],[32,2],[128,1],[64,2],[144,1],[512,2]]],[2376,2376,2,[[1,2],[2,2],[16,1],[8,1],[256,2],[4,2],[32,2],[520,1],[144,1],[64,2],[128,1],[512,1]],2,[[1,2],[2,2],[16,1],[8,1],[256,2],[4,2],[32,2],[512,1],[128,1],[64,2],[144,1],[520,1]]],[2772,3024,2,[[1,2],[2,1],[18,1],[8,1],[256,2],[4,2],[32,2],[520,1],[144,1],[64,2],[128,1],[512,1]],2,[[1,2],[2,2],[8,1],[256,2],[4,2],[32,2],[512,1],[128,2],[64,2],[520,1]]],[3168,3168,2,[[1,2],[18,2],[8,1],[256,1],[4,2],[32,2],[520,1],[144,1],[80,1],[64,1],[128,1],[768,1]],2,[[1,2],[2,2],[8,2],[256,2],[4,2],[32,2],[128,2],[64,2]]],[3432,3432,2,[[1,2],[18,2],[8,1],[256,1],[4,1],[32,1],[36,1],[520,1],[144,1],[80,1],[64,1],[128,1],[768,1]],2,[[1,2],[2,2],[8,2],[256,2],[4,1],[36,1],[32,1],[128,2],[64,2]]],[3872,3872,2,[[1,1],[257,1],[18,2],[8,1],[4,1],[32,1],[36,1],[520,1],[144,1],[80,1],[64,1],[128,1],[768,1]],2,[[1,1],[256,1],[2,2],[8,2],[257,1],[4,1],[36,1],[32,1],[128,2],[64,2]]],[4158,4576,2,[[1,1],[257,1],[18,1],[10,1],[4,1],[32,1],[36,1],[520,1],[144,1],[80,2],[128,1],[768,1]],2,[[1,2],[10,1],[520,1],[4,1],[36,1],[32,1],[512,1],[128,2],[64,2],[2,1]]],[4752,4752,2,[[1,1],[257,1],[18,1],[10,1],[32,1],[36,1],[260,1],[520,1],[72,1],[584,1],[144,1],[128,1]],2,[[1,2],[2,1],[90,1],[144,1],[520,1],[4,1],[36,1],[32,1],[512,1],[64,1],[128,1]]],[5082,5544,2,[[1,1],[3,1],[10,1],[32,1],[36,1],[260,1],[584,1],[144,1],[80,1],[128,1],[768,1]],4,[[1,2],[522,2],[3,2],[512,2],[4,2],[36,2],[32,2],[64,2],[128,4],[72,2]]],[5616,5616,6,[[1,2],[257,2],[3,2],[18,1],[8,1],[10,1],[530,2],[36,3],[260,3],[520,1],[72,1],[584,2],[144,3],[96,3],[128,3],[768,1]],6,[[1,4],[256,2],[16,1],[72,1],[522,1],[144,1],[8,2],[512,2],[4,3],[36,1],[32,3],[871,1],[64,1],[879,1],[128,5],[520,1],[2,1]]],[6048,6552,4,[[257,2],[3,2],[8,1],[530,2],[32,1],[36,2],[260,2],[520,1],[72,1],[584,1],[144,1],[208,1],[96,1],[128,2]],4,[[1,2],[256,2],[4,2],[8,2],[144,2],[383,2],[2,2],[32,2],[64,2],[128,2]]],[7392,7392,8,[[1,2],[3,3],[5,2],[9,1],[8,1],[10,1],[530,1],[386,3],[36,4],[260,2],[520,1],[72,1],[584,3],[144,1],[208,3],[48,3],[96,1],[128,1],[768,3]],8,[[1,4],[256,3],[146,3],[4,3],[8,2],[36,1],[16,1],[520,1],[512,3],[895,1],[383,1],[128,4],[2,1],[32,3],[783,2],[64,2],[72,1],[960,1]]]];
const keys=[...new Set(first.values())].sort((a,b)=>a-b);
if(first.size!==30||[...first].some(([a,k])=>k<792&&p(a&512)))throw Error("initial rank");
for(let i=0;i<checks.length;i++){
 const [k,last,d,P,e,W]=checks[i];
 const x=checks[i+1]?.[0]??7393;
 if(keys.filter(z=>z<x).at(-1)!==last||sum(P)*e!==sum(W)*d||
 P.some(([a,n])=>!(n>0&&first.has(a)&&first.get(a)<=k))||
 W.some(([a,n])=>!(n>0&&a>0&&a<1024)))throw Error("plateau metadata");
 for(let v=1;v<1024;v++)if(cut(v,P)<d)throw Error("primal distance");
 for(const [a,z] of first)if(z<=last&&cut(a,W)>e)throw Error("dual capacity");
}
```

This is the absolute ten-bit incidence code. Neither raw hidden-order recovery nor the Collatz conjecture is asserted here.
