# Exact read-versus-aperture frontier at every distance 8h

On the widened centered 30-wrap Collatz board, with distinct products and **absolute incidence** distance 8h, the whole limiting geometric tradeoff is exact on both rails. It refines the [tight 37h result](https://github.com/eliottcassidy2000/math/blob/132c70528987cf5e41a36c9bd8f28bb0f4f835be/research/heraclitus_collatz_widened_sharp_distance_eight_aperture_20261216.md) and the first [40h construction](https://github.com/eliottcassidy2000/math/blob/d7d29a4b663f4019cee1c9282b6c16bc4b82c178/research/heraclitus_collatz_widened_aperture_three_extra_reads_20261216.md). If the phase cutoff is K/242, the limiting radius coefficient relative to sqrt(least order) is sqrt(K/242). At each next breakpoint the exact read count drops:

| K | Minimum number of cells from this phase until the next breakpoint |
|---:|---:|
| 792 | 80h |
| 2016 | 76h |
| 2376 | 72h |
| 2772 | 68h |
| 3168 | 64h |
| 3432 | 60h |
| 3872 | 56h |
| 4158 | 52h |
| 4752 | 48h |
| 5082 | 44h |
| 5616 | ceil(124h/3) |
| 6048 | 40h |
| 7392 | 37h |

Below K=792 some singleton is unreadable (site 9). In particular **40h reads have sharp radius sqrt(3024/121)**, and not just sqrt(3276/121). Equivalently the coefficient is sqrt(3024)/11. The next decrease allows ceil(124h/3) reads and reaches sqrt(2808)/11. Radius values here are infima: for each fixed finite bank and each positive epsilon the previously proved [simultaneous widen-and-factor construction](https://github.com/eliottcassidy2000/math/blob/cc92495b2625b30efad844b0b20e0a7cf62932d5/research/collatz-widened-centered-all-supports-square-root-lift.md) realizes an arbitrarily close coefficient with genuine merger orders. This does not keep the original gap 12 fixed.

## Why the stepped frontier is exact

For a mask m and a nonzero input difference u use c_u(m)=parity(u&m). For each row below the exact certificates are (phase, per-cell capacity, nonnegative integer cut weights, attaining bank at h=1). The weights charge every mask below the *next* breakpoint by at most the given capacity. Since every cut must see distance 8h, the total weight divided by that capacity, times 8h and rounded up, is a lower bound throughout the plateau. The displayed bank at the start of each plateau has the required length and checks all 1023 cuts. Multiply by h for every row except 5616. For that row two additional banks at h=2 and h=3, of lengths 83 and 124, close all residue classes by adding copies of the h=3 bank. The certificates are exact integers; no linear-program solver is required for verification.

A mask can be used whenever its first phase is within the cutoff, with repetitions physically realized by widening sufficiently for each finite bank. The interval comparison is asymptotic: at each queried phase theta the product is theta times the least order plus O(widening), while widening divided by the least order tends to zero. Distinct slopes cannot hand a forbidden late mask to a smaller radius. Zero masks never help a minimum-length bank.

## Replay
```js
const T=[[1,1],[21,11],[26,11],[27,22],[126,121],[156,121],[216,121],[336,121],[16,11],[36,11]];
const phases=new Map(),F=new Map();
for(let i=0;i<T.length;i++)for(let j=1;j<=30;j++){
 const [a,b]=T[i],p=242*j*a/b;if(p>=31*242)continue;
 if(!phases.has(p))phases.set(p,[]);phases.get(p).push([i,j]);
}
for(const [p,A] of phases){let m=0;for(const [i] of A.sort((a,b)=>b[1]-a[1])){m|=1<<i;F.set(m,Math.min(F.get(m)??Infinity,p));}}
if(F.size!==30||[...F].some(([m,k])=>k<792&&(512&m)))throw Error("palette");
const rows=[[792,1,[[1,1],[2,1],[4,1],[8,1],[16,1],[32,1],[64,1],[128,1],[256,1],[512,1]],[[1,8],[16,8],[8,8],[32,8],[256,8],[64,8],[2,8],[4,8],[128,8],[512,8]]],[2016,2,[[1,2],[2,2],[4,2],[8,2],[16,1],[32,2],[64,2],[128,1],[144,1],[256,2],[512,2]],[[1,8],[16,4],[8,8],[32,8],[256,8],[64,8],[2,8],[4,8],[128,4],[512,8],[144,4]]],[2376,2,[[1,2],[2,2],[4,2],[8,1],[16,1],[32,2],[64,2],[128,1],[144,1],[256,2],[512,1],[520,1]],[[1,8],[16,4],[8,4],[32,8],[256,8],[64,8],[2,8],[4,8],[128,4],[512,4],[144,4],[520,4]]],[2772,2,[[1,2],[2,2],[4,2],[8,1],[32,2],[64,2],[128,2],[256,2],[512,1],[520,1]],[[1,8],[8,4],[32,8],[256,8],[64,8],[2,4],[4,8],[128,4],[512,4],[144,4],[520,4],[18,4]]],[3168,1,[[1,1],[2,1],[4,1],[8,1],[32,1],[64,1],[128,1],[256,1]],[[1,8],[8,4],[32,8],[256,4],[64,8],[2,4],[4,8],[128,4],[144,4],[520,4],[18,4],[768,4]]],[3432,2,[[1,2],[2,2],[4,1],[8,2],[32,1],[36,1],[64,2],[128,2],[256,2]],[[1,8],[8,4],[32,4],[256,4],[64,8],[2,4],[4,4],[128,4],[144,4],[520,4],[18,4],[768,4],[36,4]]],[3872,2,[[1,2],[2,2],[4,1],[8,1],[32,1],[36,1],[64,2],[128,2],[512,1],[520,1]],[[1,4],[8,4],[32,4],[64,8],[2,4],[4,4],[128,4],[144,4],[520,4],[18,4],[768,4],[36,4],[257,4]]],[4158,2,[[1,2],[2,2],[4,1],[32,1],[36,1],[64,2],[128,2],[512,2]],[[1,4],[32,4],[64,8],[4,4],[128,4],[144,4],[520,4],[18,4],[768,4],[36,4],[257,4],[10,4]]],[4752,2,[[1,2],[2,1],[4,1],[32,1],[36,1],[64,1],[74,1],[128,2],[512,1],[520,1]],[[1,4],[32,4],[64,4],[4,4],[128,4],[144,4],[18,4],[768,4],[36,4],[257,4],[10,4],[584,4]]],[5082,2,[[1,1],[3,1],[4,1],[32,1],[36,1],[64,1],[72,1],[128,2],[512,1],[522,1]],[[1,4],[32,4],[128,4],[144,4],[80,4],[768,4],[36,4],[10,4],[260,4],[584,4],[3,4]]],[5616,6,[[1,4],[2,1],[4,3],[8,2],[16,1],[32,3],[36,1],[64,1],[72,1],[128,5],[144,1],[256,2],[512,2],[520,1],[522,1],[871,1],[879,1]],[[1,1],[8,1],[32,1],[64,1],[128,4],[512,1],[144,4],[520,2],[18,1],[36,4],[257,4],[10,1],[260,4],[72,2],[584,2],[3,3],[530,3],[96,3]]],[6048,2,[[1,1],[2,1],[4,1],[8,1],[32,1],[64,1],[128,1],[144,1],[256,1],[383,1]],[[8,2],[32,2],[128,4],[144,2],[520,2],[36,4],[257,4],[260,4],[72,2],[584,2],[3,4],[530,4],[96,2],[208,2]]],[7392,8,[[1,4],[2,1],[4,3],[8,2],[16,1],[32,4],[64,2],[72,1],[128,4],[146,3],[256,3],[383,1],[512,3],[520,1],[779,1],[783,1],[895,1],[960,1]],[[1,1],[8,1],[2,1],[128,1],[144,1],[520,1],[80,1],[768,3],[36,4],[260,1],[72,1],[584,3],[3,2],[530,1],[96,1],[208,2],[5,3],[9,2],[48,3],[386,4]]]];
const more=[[2,[[1,2],[8,3],[32,1],[64,1],[4,2],[128,8],[144,8],[520,3],[18,2],[768,2],[36,8],[257,8],[10,2],[260,6],[72,3],[584,5],[3,6],[530,6],[96,7]]],[3,[[1,4],[8,4],[4,4],[128,12],[144,12],[520,4],[18,4],[768,4],[36,12],[257,12],[10,4],[260,8],[72,4],[584,8],[3,8],[530,8],[96,12]]]];
const par=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1};
const cut=(x,L)=>L.reduce((s,[u,w])=>s+w*par(u&x),0);
const sum=L=>L.reduce((s,[_,w])=>s+w,0);
function bank(A,K,h,n){if(A.some(([m,x])=>!F.has(m)||F.get(m)>K||x<=0)||sum(A)!==n)throw Error("size");for(let u=1;u<1024;u++)if(cut(u,A)<8*h)throw Error("distance");}
for(let i=0;i<rows.length;i++){
 const [K,b,W,A]=rows[i],next=rows[i+1]?.[0]??Infinity;
 for(const [m,p] of F)if(p<next&&cut(m,W)>b)throw Error("dual capacity");
 bank(A,K,1,Math.ceil(8*sum(W)/b));
}
for(const [h,A] of more)bank(A,5616,h,Math.ceil(124*h/3));
```
