# The sharp square-root aperture for optimal widened distance-eight blocks

For the centered widened layout, let d=8h and require the optimal **37h physical products** in the absolute incidence code. The limiting minimum common-square radius, in units of the square root of the least order, is exactly

    sqrt(336/11).

This is an infimum of asymptotic aperture constants: for each fixed h and each ε>0 the constant sqrt(336/11)+ε is possible on both actual widened rails. The result is about the same centered palette, not arbitrary newly chosen Collatz layouts or the raw hidden-order game. It complements the [existence at all distances](https://github.com/eliottcassidy2000/math/blob/f9cb60cc62dad2588e38e234662c10bf391ad491/research/collatz-widened-30-wrap-absolute-all-distances.md) and the [simultaneous quadratic-root lift](https://github.com/eliottcassidy2000/math/blob/cc92495b2625b30efad844b0b20e0a7cf62932d5/research/collatz-widened-centered-all-supports-square-root-lift.md).

## One cut ledger forces a late phase

Use the positive cut weights of sum 37. At distance d and length 37d/8 all their supported cut distances equal d, and every used mask has weight eight. A signed combination of these same cuts (given in the replay) has coefficient sum −3 and, on weight-eight masks, is exactly eight times the indicator of mask 80 minus eight times the indicator of mask 386. Thus

    x386 − x80 = 3d/8.

In particular every optimal bank must read mask 386 at least 3h times. The centered palette sweep has only one phase carrying it, **336/11**. Every cell there has product (336/11+o(1)) times the minimum order, so a common square needs at least the claimed limiting radius. This is a different mask from **584**, which controls narrow product stock at a fixed integer root.

Conversely, the known 37-mask increment of distance eight uses nothing above phase 336/11 if each mask is assigned one of its earliest phases. The sweep below checks both the latest needed phase and the distance of the increment. Repeat the multiset h times and realize all its cells at these phases by the simultaneous quadratic-root method. Fix the rational balance of factors, and hence the small aperture margin, before choosing the widening. This matches the limiting lower bound and keeps the square below wrap 31.

## How much widening this factoring method needs

The same replay finds mask 584 only at phase θ=216/11. There exactly three quotient strips align, with wrap indices 16,11,6. Since the centers are nested, their triple intersection is the entire smallest strip, of product width 72D for widening D. In the linked symmetric-factor construction literal products at this phase have the form θ(DM+C−q²a²), with a a nonnegative integer and fixed positive integer q (a common factor denominator). Hence the allowed interval for q²a² has width 72D/θ=11D/3. To fit k distinct cells, it must span at least q²(k−1)², since k distinct nonnegative integer squares have at least that diameter before scaling. The separate [exact cut count for mask 584](https://github.com/eliottcassidy2000/math/blob/df3e6c7dad273d049e53f6d85cfee9536bba94c1/research/collatz-thirty-wrap-mask-584-forced-radius-cliff.md) gives k=3h, so this method necessarily pays

    D ≥ (3/11) q²(3h−1)².

For any fixed factor balance and the finite increment pattern, the open normalized offset intervals have positive limiting widths. At C=O(D) and a=O(√D), adjacent square values have spacing O(√D) in the unnormalized offset coordinate. Consequently each chosen interval of width Θ(D) supplies Ω(√D) candidates, enough to allocate all O(h) reports with D=O(h²). Rounding D upward to a power of four changes the constant by less than four. Thus quadratic widening is **sharp for this symmetric integer square-offset method**. No quadratic lower bound is claimed for other ways of factoring cells.

```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const map=new Map();
for(let i=0;i<Z.length;i++)for(let j=1;j<=30;j++){
 const [a,b]=Z[i], n=j*a*242/b;
 if(n>=31*242)continue;
 if(!map.has(n))map.set(n,[]);map.get(n).push([j,i]);
}
const phases=new Map();
for(const [n,row] of [...map].sort((a,b)=>a[0]-b[0])){
 let mask=0;for(const [j,i] of row.sort((a,b)=>b[0]-a[0])){
   mask|=1<<i;if(!phases.has(mask))phases.set(mask,[]);phases.get(mask).push(n);
 }
}
const W=[[783,2],[1,4],[8,2],[2,1],[256,3],[960,1],[383,1],[32,3],[4,3],[146,3],[64,2],[72,1],[128,4],[16,1],[36,1],[512,3],[520,1],[895,1]],H=[[783,-2],[8,-2],[2,-3],[256,-1],[960,1],[383,1],[32,-1],[4,3],[146,3],[64,2],[72,1],[128,-4],[16,1],[36,-3],[512,-1],[520,1],[895,1]], I=[[1,1],[3,2],[5,3],[9,2],[2,1],[530,1],[386,4],[36,4],[260,1],[8,1],[520,1],[72,1],[584,3],[144,1],[80,1],[208,2],[48,3],[96,1],[128,1],[768,3]];
const parity=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
const cost=(a,W)=>W.reduce((s,[v,w])=>s+w*parity(v&a),0);
if(phases.size!==30||H.reduce((s,[v,w])=>s+w,0)!==-3)throw Error("palette");
for(const [a] of phases){
 const w=cost(a,W);
 if(w>8||(w===8&&cost(a,H)!==8*(Number(a===80)-Number(a===386))))throw Error("signed inequality");
}
if(Math.max(...I.map(([a])=>Math.min(...phases.get(a))))!==7392||
 new Set(phases.get(386)).size!==1||phases.get(386)[0]!==7392||
 new Set(phases.get(584)).size!==1||phases.get(584)[0]!==4752)throw Error("phases");
const bits=I.flatMap(([a,n])=>Array(n).fill(a));
if(bits.length!==37||Math.min(...Array.from({length:1023},(_,i)=>bits.reduce((s,a)=>s+parity(a&(i+1)),0)))!==8)
 throw Error("optimal increment");
```
