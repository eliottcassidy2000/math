# The widened absolute-code length/aperture frontier

This answers the one-spare-read question from the [sharp 37h-cell aperture](https://github.com/eliottcassidy2000/math/blob/132c70528987cf5e41a36c9bd8f28bb0f4f835be/research/heraclitus_collatz_widened_sharp_distance_eight_aperture_20261216.md). On the same widened centered 30-wrap board, at distance 8h the limiting square-root aperture **cannot shrink with fewer than 3h additional cells**. A bank of exactly **40h** cells attains the first improvement: its limiting radius is **sqrt(3024/121) sqrt(N)**, rather than sqrt(336/11) sqrt(N), where N is the least order. In particular one spare read never shrinks the limiting aperture. The holds for either rail, and refers to the absolute ten-bit parity-incidence report, not recovery from a single hidden table.

## Complete divisible-distance frontier

Let c/242 be the permitted maximum leading product phase. The infimum limiting radius constant is the square root of the chosen phase. The columns below give the smallest possible length divided by distance at each breakpoint when the target distance is divisible by 24. Between breakpoints the last rate is valid. For arbitrary distances the rates remain lower bounds and are attained whenever the displayed seed distance divides the target. Below phase 792/242, site 9 is not seen at all.

| c | Optimal rate | Seed distance |
|---:|---:|---:|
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

At distance 8h, both last seeds divide the target. The phase below 6048 has rate at least 31/6, so it cannot realize the 40h-cell bank. For every phase below 7392 the rate is at least 5. These are exact finite integer certificates, not numerical LP assumptions and not a claim that rounding the displayed rates gives every indivisible-distance optimum.

## Proof and replay

At each coincident phase, on either rail all active strips are nested around the same center, ordered by decreasing wrap index. Thus a support mask first occurs at the first phase where it is a prefix in this ordering. Use the [phase/palette argument](https://github.com/eliottcassidy2000/math/blob/132c70528987cf5e41a36c9bd8f28bb0f4f835be/research/heraclitus_collatz_widened_sharp_distance_eight_aperture_20261216.md) and the [simultaneous factoring lift](https://github.com/eliottcassidy2000/math/blob/f9cb60cc62dad2588e38e234662c10bf391ad491/research/collatz-widened-30-wrap-absolute-all-distances.md) to make any finite multiset, with sufficient widening, a bank of distinct physical products in a common square with the stated infimum constant. Conversely a mask first appearing at phase theta cannot occur in a square with limiting radius constant less than sqrt(theta).

For each breakpoint c, the replay gives an integer primal seed of distance g at phases ≤c, and positive integer weights on input differences charging each mask at most b even just below the *next* breakpoint. Multiply the constraints requiring distance d by these weights and sum. They force length at least d·(sum of weights)/b. That ratio agrees exactly with seed length/g in every row below. Scaling the seed then attains the stated optimum. The profile relies on arbitrarily many distinct products after widening, not infinite stock at a fixed original root.

```js
const T=[[1,1],[21,11],[26,11],[27,22],[126,121],[156,121],[216,121],[336,121],[16,11],[36,11]];
const A=new Map(),F=new Map();
for(let i=0;i<T.length;i++)for(let j=1;j<=30;j++){
 const [a,b]=T[i],p=242*j*a/b;
 if(!Number.isInteger(p))throw Error("phase denominator");
 if(p>=31*242)continue;
 if(!A.has(p))A.set(p,[]);A.get(p).push([i,j]);
}
for(const [p,S] of [...A].sort((a,b)=>a[0]-b[0])){
 let m=0;for(const [i,j] of S.sort((a,b)=>b[1]-a[1])){m|=1<<i;if(!F.has(m))F.set(m,p);}
}
if(F.size!==30||[...F].some(([m,p])=>((m>>9)&1)&&p<792))throw Error("mask palette");
const C=[
 [792,[1,[[1,1],[2,1],[4,1],[8,1],[16,1],[32,1],[64,1],[128,1],[256,1],[512,1]]],[1,[[2,1],[4,1],[8,1],[16,1],[32,1],[64,1],[128,1],[256,1],[512,1],[1,1]]]],
 [2016,[2,[[1,2],[2,2],[4,2],[8,2],[16,1],[32,2],[64,2],[128,1],[144,1],[256,2],[512,2]]],[2,[[2,2],[4,2],[8,2],[16,1],[32,2],[64,2],[128,1],[256,2],[144,1],[512,2],[1,2]]]],
 [2376,[2,[[1,2],[2,2],[4,2],[8,1],[16,1],[32,2],[64,2],[128,1],[144,1],[256,2],[512,1],[520,1]]],[2,[[2,2],[4,2],[8,1],[16,1],[32,2],[64,2],[128,1],[256,2],[144,1],[512,1],[520,1],[1,2]]]],
 [2772,[2,[[1,2],[2,1],[4,2],[8,1],[18,1],[32,2],[64,2],[128,1],[144,1],[256,2],[512,1],[520,1]]],[2,[[2,2],[4,2],[8,1],[32,2],[64,2],[128,2],[256,2],[512,1],[520,1],[1,2]]]],
 [3168,[2,[[1,2],[2,1],[4,2],[8,1],[18,1],[32,2],[64,1],[80,1],[128,2],[256,1],[520,1],[768,1]]],[1,[[2,1],[4,1],[8,1],[32,1],[64,1],[128,1],[256,1],[1,1]]]],
 [3432,[2,[[1,2],[2,1],[4,1],[8,1],[18,1],[32,1],[36,1],[64,1],[80,1],[128,2],[256,1],[520,1],[768,1]]],[2,[[2,2],[4,1],[8,2],[32,1],[64,2],[36,1],[128,2],[256,2],[1,2]]]],
 [3872,[2,[[1,1],[2,1],[4,1],[8,1],[18,1],[32,1],[36,1],[64,1],[80,1],[128,2],[257,1],[520,1],[768,1]]],[2,[[2,2],[4,1],[8,1],[32,1],[64,2],[36,1],[128,2],[512,1],[520,1],[1,2]]]],
 [4158,[2,[[1,1],[4,1],[10,1],[18,1],[32,1],[36,1],[64,1],[80,1],[128,2],[257,1],[520,1],[768,1]]],[2,[[2,2],[4,1],[32,1],[64,2],[36,1],[128,2],[512,2],[1,2]]]],
 [4752,[2,[[1,1],[10,1],[18,1],[32,1],[36,1],[64,1],[128,1],[144,1],[257,1],[260,1],[512,1],[584,1]]],[2,[[2,1],[4,1],[74,1],[32,1],[64,1],[36,1],[128,2],[512,1],[520,1],[1,2]]]],
 [5082,[2,[[3,1],[10,1],[32,1],[36,1],[80,1],[128,1],[144,1],[257,1],[260,1],[512,1],[584,1]]],[2,[[2,1],[779,1],[32,2],[72,1],[64,1],[128,2],[256,1],[512,1],[1,1]]]],
 [5616,[6,[[3,3],[8,1],[10,1],[32,1],[36,3],[72,1],[80,1],[96,2],[128,3],[144,3],[257,3],[260,3],[512,1],[520,1],[530,2],[584,2]]],[6,[[2,1],[4,3],[8,2],[16,1],[32,3],[72,1],[64,1],[36,1],[128,5],[879,1],[256,2],[522,1],[512,2],[871,1],[520,1],[144,1],[1,4]]]],
 [6048,[4,[[3,2],[8,1],[32,1],[36,2],[72,1],[96,1],[128,2],[144,1],[208,1],[257,2],[260,2],[520,1],[530,2],[584,1]]],[2,[[2,1],[4,1],[8,1],[32,1],[64,1],[128,1],[383,1],[256,1],[144,1],[1,1]]]],
 [7392,[8,[[1,1],[2,1],[3,2],[5,3],[8,1],[9,2],[36,4],[48,3],[72,1],[80,1],[96,1],[128,1],[144,1],[208,2],[260,1],[386,4],[520,1],[530,1],[584,3],[768,3]]],[8,[[2,1],[4,3],[8,2],[16,1],[779,1],[32,4],[64,2],[383,1],[128,4],[960,1],[256,3],[72,1],[512,3],[520,1],[783,1],[895,1],[146,3],[1,4]]]]
];
const par=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
const cut=(z,T)=>T.reduce((s,[m,v])=>s+v*par(z&m),0);
for(let i=0;i<C.length;i++){
 const [p,[g,B],[b,W]]=C[i],next=C[i+1]?.[0]??Infinity;
 if(B.some(([m,k])=>!F.has(m)||F.get(m)>p||k<1)||W.some(([m,k])=>k<1))throw Error("seed or weights");
 if(B.reduce((s,[m,k])=>s+k,0)*b!==W.reduce((s,[m,k])=>s+k,0)*g)throw Error("duality");
 for(let z=1;z<1024;z++)if(cut(z,B)<g)throw Error("distance");
 for(const [m,f] of F)if(f<next&&cut(m,W)>b)throw Error("aperture weight");
}
```

The particularly short last-but-one certificate uses the eight weighted differences 4,8,32,36,128,520,512,1, with weights 1,1,1,1,2,1,1,2 and charge at most two per nonlate mask. It is a stronger obstruction than charging the lost mask 386 alone: every bank avoiding the late phase must pay five reports per unit of distance.
