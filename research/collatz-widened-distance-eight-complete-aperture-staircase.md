# Exact aperture–length staircase for distance 8h on the widened 30-wrap board

The [40-cell budget](./heraclitus_collatz_widened_aperture_three_extra_reads_20261216.md) first reaches distance eight at squared limiting aperture **3024/121**, not the earlier upper witness 3276/121. The radius constant is sqrt(3024/121), just below 5. More generally, the entire aperture frontier is exact on both rails for all integers h≥1, with no claim about a fixed small widening factor. We recover ten absolute incidence bits, not a raw twenty-table order label.

Use p = 242 times the limiting squared aperture (radius divided by sqrt(smallest order), then squared). The value at a breakpoint is an infimum over the widened physical constructions. The exact number of reads for distance 8h is:

| First p | Exact reads |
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

Each row lasts until the next one. There is no finite-distance-positive bank below 792 because no available mask hits site 9. In particular, the preceding branch at p=5616 needs at least (124/3)h >40h, so the 40h aperture cutoff is exact, not just an upper example.

## Proof and physical scope

The [centered strip sweep](./heraclitus_collatz_widened_sharp_distance_eight_aperture_20261216.md) gives the first phase of each of the 30 masks. At each phase count down the wrap indices; the resulting nested supports are the prefixes of that list. The replay reconstructs that palette from the ten ratios. A squared aperture strictly below a mask's first phase excludes every occurrence of that mask when the original root grows. Conversely, the [simultaneous widening and balanced factoring lift](./collatz-widened-centered-all-supports-square-root-lift.md) realizes any finite list from the retained masks, including repeated profiles at distinct products, with radius constant arbitrarily close to the square root of their largest phase. Widening may depend on h. This neither changes the original gap-12 factor stock nor claims a better asymptotic widening rate.

For each row the certificate has a nonnegative integer cut-weight list W, with each allowed mask before the *next* breakpoint charged at most its supplied normalization s. At distance 8h this forces n≥ceil(8h·sum(W)/s). The integer upper witnesses are checked against all 1,023 nonzero differences. Every row scales from h=1 except p=5616. There the size-42, size-83 and size-124 witnesses at h=1,2,3 can be concatenated using the size-124 block and the appropriate remainder, yielding exactly ceil(124h/3). Each palette lift then uses fresh products for the combined multiset.

For discovery I used a numerical linear solver and integer search, but neither is needed to verify the result: the code below checks the exact witnesses and all rational lower bounds after clearing denominators.

```js
const A=[[1,242],[16,252],[8,297],[32,312],[256,352],[64,432],[2,462],[4,572],[128,672],[512,792],[144,2016],[520,2376],[18,2772],[80,3024],[768,3168],[36,3432],[257,3872],[10,4158],[260,4576],[72,4752],[584,4752],[3,5082],[530,5544],[96,5616],[208,6048],[5,6292],[9,6534],[48,6552],[258,7392],[386,7392]];
const C=[[792,[[1,8],[16,8],[8,8],[32,8],[256,8],[64,8],[2,8],[4,8],[128,8],[512,8]],[[1,6],[2,6],[4,6],[8,6],[16,6],[32,6],[64,6],[128,6],[256,6],[512,6]],6],[2016,[[1,8],[16,4],[8,8],[32,8],[256,8],[64,8],[2,8],[4,8],[128,4],[512,8],[144,4]],[[1,6],[2,6],[4,6],[8,6],[16,3],[32,6],[64,6],[128,3],[144,3],[256,6],[512,6]],6],[2376,[[1,8],[16,4],[8,4],[32,8],[256,8],[64,8],[2,8],[4,8],[128,4],[512,4],[144,4],[520,4]],[[1,6],[2,6],[4,6],[8,3],[16,3],[32,6],[64,6],[128,3],[144,3],[256,6],[512,3],[520,3]],6],[2772,[[1,8],[8,4],[32,8],[256,8],[64,8],[2,4],[4,8],[128,4],[512,4],[144,4],[520,4],[18,4]],[[1,6],[2,6],[4,6],[8,3],[32,6],[64,6],[128,6],[256,6],[512,3],[520,3]],6],[3168,[[1,8],[8,4],[32,8],[256,4],[64,4],[2,4],[4,8],[144,8],[520,4],[18,4],[80,4],[768,4]],[[1,6],[2,6],[4,6],[8,3],[32,6],[64,6],[128,6],[256,3],[520,3],[768,3]],6],[3432,[[1,8],[8,4],[32,4],[256,4],[64,4],[2,8],[4,4],[128,4],[144,4],[520,4],[80,4],[768,4],[36,4]],[[1,6],[2,6],[4,3],[8,3],[32,3],[36,3],[64,6],[128,6],[256,3],[512,3],[776,3]],6],[3872,[[1,4],[8,4],[32,4],[64,4],[2,4],[4,4],[128,8],[520,4],[18,4],[80,4],[768,4],[36,4],[257,4]],[[1,3],[2,6],[4,3],[8,3],[32,3],[36,3],[64,6],[128,6],[257,3],[520,3],[768,3]],6],[4158,[[1,4],[32,4],[64,4],[4,4],[128,8],[520,4],[18,4],[80,4],[768,4],[36,4],[257,4],[10,4]],[[1,6],[2,3],[4,3],[8,3],[32,3],[36,3],[64,6],[128,6],[512,3],[522,3]],6],[4752,[[1,4],[32,4],[64,4],[128,4],[512,4],[144,4],[18,4],[36,4],[257,4],[10,4],[260,4],[584,4]],[[1,6],[2,3],[4,3],[32,3],[36,3],[64,3],[72,3],[128,6],[512,3],[522,3]],6],[5082,[[1,4],[32,4],[128,4],[144,4],[80,4],[768,4],[36,4],[10,4],[260,4],[584,4],[3,4]],[[1,3],[2,3],[32,3],[36,3],[64,3],[72,3],[128,6],[260,3],[512,3],[779,3]],6],[5616,[[1,2],[128,4],[144,4],[80,2],[768,2],[36,4],[257,2],[10,2],[260,4],[72,2],[584,4],[3,4],[530,2],[96,4]],[[1,4],[2,1],[4,3],[8,2],[16,1],[32,3],[36,1],[64,1],[72,1],[128,5],[144,1],[256,2],[512,2],[520,1],[522,1],[871,1],[879,1]],6],[6048,[[8,2],[32,2],[128,4],[144,2],[520,2],[36,4],[257,4],[260,4],[72,2],[584,2],[3,4],[530,4],[96,2],[208,2]],[[1,3],[2,3],[8,3],[32,3],[36,3],[128,6],[256,3],[512,3],[783,3]],6],[7392,[[1,2],[8,1],[128,1],[144,1],[520,1],[768,3],[36,4],[10,1],[260,2],[72,1],[584,3],[3,3],[530,1],[96,1],[208,3],[5,2],[9,1],[48,3],[386,3]],[[1,12],[2,3],[4,9],[8,6],[16,3],[32,12],[64,6],[72,3],[128,12],[146,9],[256,9],[383,3],[512,9],[520,3],[779,3],[783,3],[895,3],[960,3]],24]];
const extra=[[[1,3],[8,2],[128,8],[512,2],[144,8],[520,2],[18,2],[80,1],[768,1],[36,8],[257,7],[10,3],[260,8],[72,3],[584,6],[3,6],[530,5],[96,8]],[[1,4],[8,4],[128,12],[512,4],[144,12],[520,4],[18,4],[36,12],[257,12],[10,4],[260,12],[72,4],[584,8],[3,8],[530,8],[96,12]]];
const T=[[1,1],[21,11],[26,11],[27,22],[126,121],[156,121],[216,121],[336,121],[16,11],[36,11]];
const G=new Map(), F=new Map();
for(let i=0;i<10;i++)for(let j=1;j<=30;j++){
 const [a,b]=T[i],p=242*j*a/b;if(!Number.isInteger(p))throw Error("phase");
 if(p>=31*242)continue;
 if(!G.has(p))G.set(p,[]);
 G.get(p).push([i,j]);
}
for(const [p,L] of G){
 let m=0;for(const [i,j] of L.sort((a,b)=>b[1]-a[1])){
  m|=1<<i;F.set(m,Math.min(p,F.get(m)??Infinity));
 }
}
if(F.size!==30||A.length!==30||A.some(([a,p])=>F.get(a)!==p))throw Error("palette");
const par=v=>{v^=v>>8;v^=v>>4;v^=v>>2;v^=v>>1;return v&1;};
const dot=(v,B)=>B.reduce((s,[a,n])=>s+n*par(v&a),0);
function check(p,B,h,n){
 if(B.reduce((s,x)=>s+x[1],0)!==n||B.some(([a,m])=>!(m>0)||!(F.get(a)<=p))||
  Array.from({length:1023},(_,i)=>i+1).some(v=>dot(v,B)<8*h))throw Error("bank");
}
for(let i=0;i<C.length;i++){
 const [p,B,W,s]=C[i], maxPhase=i+1<C.length?C[i+1][0]:31*242;
 if(A.some(([a,t])=>t<maxPhase&&dot(a,W)>s))throw Error("dual column");
 const w=W.reduce((a,x)=>a+x[1],0), lower=Math.ceil(8*w/s);
 check(p,B,1,lower);
 if(p===5616){if(8*w*3!==124*s)throw Error("fraction");check(p,extra[0],2,83);check(p,extra[1],3,124);}
 else if(lower*s!==8*w)throw Error("integer slope");
}
if(A.some(([a,p])=>p<792&&(a&512)))throw Error("first threshold");
```
