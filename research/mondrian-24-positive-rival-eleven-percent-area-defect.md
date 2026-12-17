# The false Mondrian parity needs more than 11% area error

On the fixed positive directed contact model of the 24-piece rectangle, take the published normalized width and half-height arrays (box 16,128 by 6,600, common area A=4,435,200). The [second parity placement survives mod 512 and 1024](https://github.com/eliottcassidy2000/math/blob/0dabc027391af371ba01495eeee50b0b845f9cd2/research/mondrian-24-tenth-bit-coupling-and-positive-uniqueness.md) but is not a positive exact equal-area realization. There is a quantitative obstruction: if a second positive integer proposal has the same terminal coordinates, the rival odd-width support {8,9,11,13}, and all tile products congruent to A modulo 512, then **some normalized tile area differs from A by at least 487,936**. This is strictly above 11% and is a lower bound, not an attained minimum.

## An exact square-root stability identity

Write w,h for the reference widths and normalized heights and w',h' for the proposed sides, which need not give a geometric tiling. Let

    r_i = w'_i/w_i,    s_i = h'_i/h_i,    a_i = r_i s_i.

Widths are potential differences in the width graph; heights are conserved flows on that graph with given terminal flux. Testing w and w' against h and h' in all four combinations gives the same scalar WH=24A. In particular Σr_i=Σs_i=Σa_i=24. So elementary expansion gives the exact identity

    Σ(√r_i−√s_i)² = Σ(√a_i−1)².

The same proof for nonconstant reference areas A_i weights each summand by A_i. Thus all nonuniform widths/heights of a rival must be paid for by nonuniform area in this precise sense. Equal area gives uniqueness immediately. This concerns the linear contact equations and requires neither nonoverlap nor identical relative orders for free coordinate vertices. For classical uniqueness of actual order-equivalent cartograms see [Eppstein–Mumford–Speckmann–Verbeek, Lemma 3](https://ics.uci.edu/~eppstein/pubs/EppMumSpe-SJC-12.pdf#page=7). The contact-equation bound complements the [flow-residual certificate](https://github.com/eliottcassidy2000/math/blob/08dc1a6b374aa87206ea9f9a083a55011923c55a/research/mondrian-positive-contact-diagram-log-barrier-and-stability.md): ours assumes exact linear contact equations and prices a nonlinear area residual.

If all |a_i−1|≤δ, concavity of √ fixes the worst total loss at the endpoint chord. As Σa_i=24, the identity's right side is at most

    48−24(√(1−δ)+√(1+δ)).

## Two named heights spend more than the entire budget

In the rival, tiles 9 and 13 have odd widths. Since their area is 256 modulo 512, each normalized height is 256 modulo 512. Their respective published heights are 576 and 1056. The nearest possible heights on either side are 256/768 and 768/1280, respectively.

For fixed height ratio s and a∈[1−δ,1+δ], the least left-hand contribution is (√s−√(a/s))² with a the clipping of s² to that interval. Outside the zero interval in s this minimum increases as s moves away from the interval, so only the two nearest height choices on either side need testing. With δ=0.11 the four lower bounds for the displayed candidates are respectively 0.560000, 0.058700, 0.064200, 0.020700 (each strict). Therefore the two tiles contribute >0.079400, while the chord bound is <0.073000. Positive contact-equation proposals with the rival support cannot stay within 11% on all 24 areas; divisibility rounds the first violating area difference up to 487,936.

This does not eliminate the formal modular lifts, alter the mod-4 read budgets, or rule out other contact diagrams. It gives a numerical separation in the positive model that the local congruences alone do not encode.

## Exact checks

Source coordinates: [Freeman Slaughter's verified integer certificate](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/main/construction/rectangular24_coordinates.csv), also recoverable from the pinned contact arrays in the [mod-1024 replay](https://github.com/eliottcassidy2000/math/blob/0dabc027391af371ba01495eeee50b0b845f9cd2/research/mondrian-24-tenth-bit-coupling-and-positive-uniqueness.md). Each decimal inequality above is checked by integer squaring or by clearing denominators.

```js

const T=[[1,0,0,768,11550],[2,768,0,1280,6930],[3,2048,0,14080,630],[4,2048,630,1408,6300],[5,3456,630,12672,700],[6,3456,1330,1584,5600],[7,5040,1330,11088,800],[8,5040,2130,1848,4800],[9,6888,2130,7700,1152],[10,14588,2130,1540,5760],[11,6888,3282,5775,1536],[12,12663,3282,1925,4608],[13,6888,4818,4200,2112],[14,11088,4818,1575,5632],[15,768,6930,1920,4620],[16,2688,6930,6720,1320],[17,9408,6930,1680,5280],[18,12663,7890,3465,2560],[19,2688,8250,2688,3300],[20,5376,8250,1792,4950],[21,7168,8250,2240,3960],[22,11088,10450,5040,1760],[23,0,11550,5376,1650],[24,7168,12210,8960,990]];
const X=[...new Set(T.flatMap(([i,x,y,w,h])=>[x,x+w]))];
for(const b of X){
 let f=0;
 for(const [,x,,w,h] of T)f+=(+(x+w===b)-+(x===b))*h/2;
 if(f!==(b===0?-6600:b===16128?6600:0))throw Error("height flux");
}
// Every height coboundary has that same incidence structure on the width graph.
const Y=[...new Set(T.flatMap(([i,x,y,w,h])=>[y,y+h]))];
for(const a of Y)for(const b of X){
 let f=0;
 for(const [,x,y,w,h] of T)f+=(+(x+w===b)-+(x===b))*(+(y+h===a)-+(y===a));
 if(f!==(a===0?-(b===16128)+ +(b===0):a===13200?+(b===16128)- +(b===0):0))throw Error("pairing");
}
const Q=1000000n,A=4435200n;
for(const [v,lo,hi] of [[89n,943398n,943399n],[111n,1053565n,1053566n]]){
 if(!(100n*lo*lo<v*Q*Q&&v*Q*Q<100n*hi*hi))throw Error("sqrt bounds");
}
if(48n*Q-24n*(943398n+1053565n)>=73000n)throw Error("upper energy");
for(const [ref,y,v,sqHi,lower] of [
 [576n,256n,89n,943399n,560000n],[576n,768n,111n,1053566n,58700n],
 [1056n,768n,89n,943399n,64200n],[1056n,1280n,111n,1053566n,20700n]
]){
 const n=(y*100n*y+v*ref*ref)*Q-200n*ref*y*sqHi;
 const d=100n*ref*y;
 if(n<=d*lower)throw Error("lower energy");
}
const D=(11n*A/(100n*512n)+1n)*512n;
if(D!==487936n)throw Error("area unit");

```
