# The middle moving-root stock law is exactly six per unit of distance

The [30-wrap high-distance certificate](https://github.com/eliottcassidy2000/math/blob/680b847922483fa68b3df300b402b30083d7f2ef/research/collatz-thirty-wrap-stock-seven-slope-exact-fixed-and-moving-ranges.md) gave the six-slope line as a lower bound to rule out the terminal formula below 468. Here it is attained at **every integer distance 432≤d≤468** on the stabilized moving-root board:
```
n(d) = 6d − 504.
```
In particular, the bound takes over at 432, not at the next even distance. There is **no odd-distance surcharge anywhere in this interval**. The result is for the ten-bit absolute incidence code, not the single-hidden-order parity decoder, and products are subject to the stated selected-product cap.

## The five exhausted stocks

Double the cut weights: charge the ten singleton differences weight one except difference 128 weight two, and add difference 895 with weight one. The total is 12. Every allowed mask charges at most 2 except exactly 144,208,386,530,584, each of which charges 4. Those five stocks total 504. Thus 12d≤2n+2·504, and any bank attaining equality must use the full stock of each of the five. This is the same dual line already used for the seven-slope onset. The new part is a full set of integral equality witnesses, including the odd targets. The solver used to find the witnesses need not be trusted; the replay below checks all capacity and distance inequalities in exact integers. The [joint CRT product lift](https://github.com/eliottcassidy2000/math/blob/e05c5d47fe62c71e0f1b254aee406e725903a424/research/collatz-moving-root-exact-thirty-wrap-stock-horizon-192.md) realizes each bank as distinct physical cells on infinite progressions on both rails.

The interval is exact: the [single exhausted mask bound](https://github.com/eliottcassidy2000/math/blob/5266bc12de21947e80c24e2906e05a922ebadbe6/research/collatz-moving-root-finite-capacity-540-and-mask-shortage-surcharge.md) gives 5d−72, strictly above 6d−504 for d<432. The terminal seven-slope bound 7d−972 is strictly above it for d>468. This identifies the intervening five-mask stock constraint, not necessarily the full optimal curve below 432.

## Dilation costs nothing at intervening distances here

In the [widened affine family](https://github.com/eliottcassidy2000/math/blob/cffa2bfb03418611cfd20e8b8dc066bf0c4b0cc1/research/collatz-widened-moving-root-exact-stock-dilation.md), let D denote the widening factor, so every mask stock is multiplied by D. For every integer d in [432D,468D], the exact minimum is 6d−504D. Write d as a sum of D integers in [432,468] (take the floor and ceiling of d/D with the right multiplicities). Add the corresponding verified stock vectors before factoring products. Distances add as lower bounds for every input difference, counts add exactly, and all capacities are respected. The same argument with the verified base terminal witnesses gives 7d−972D for every d in [468D,540D], not just the multiples of D. The dual inequalities scale and exclude the six-slope formula outside its stated interval. This uses the common-square stock realization, not a square-root-radius claim.

```js
const T=[[1,4920],[2,984],[3,132],[4,648],[5,132],[8,3252],[9,264],[10,108],[16,4392],[18,132],[32,2976],[36,216],[48,252],[64,1296],[72,60],[80,144],[96,156],[128,444],[144,108],[208,108],[256,2208],[257,132],[258,60],[260,96],[386,132],[512,96],[520,144],[530,84],[584,72],[768,144]];
const W=[[1,1],[2,1],[4,1],[8,1],[16,1],[32,1],[64,1],[128,2],[256,1],[512,1],[895,1]];
const par=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
const cost=a=>W.reduce((s,[v,w])=>s+w*par(a&v),0);
const E=T.filter(([a])=>cost(a)>2);
if(W.reduce((s,[,w])=>s+w,0)!==12||
   E.some(([a])=>cost(a)!==4)||
   E.map(([a])=>a).join()!=="144,208,386,530,584"||
   E.reduce((s,[,u])=>s+u,0)!==504) throw Error("lower certificate");
const X=[
 [432,[0,90,66,6,132,12,216,0,0,0,0,216,78,0,60,54,138,84,108,108,0,18,60,78,132,60,72,84,72,144]],
 [433,[102,0,72,1,120,6,43,108,0,1,0,216,78,0,60,54,139,85,108,108,0,96,36,96,132,60,144,84,72,73]],
 [434,[0,31,132,0,132,0,170,31,0,2,0,216,78,0,60,54,140,86,108,108,78,0,22,86,132,61,101,84,72,116]],
 [435,[0,111,54,2,132,0,217,0,0,3,0,216,78,0,60,54,141,87,108,108,0,32,51,85,132,58,86,84,72,135]],
 [436,[0,68,96,2,122,0,218,28,0,4,0,216,70,0,44,62,150,88,108,108,40,0,24,96,132,62,74,84,72,144]],
 [437,[0,92,129,0,125,0,183,0,3,0,0,216,78,0,58,56,143,89,108,108,65,0,0,96,132,13,124,84,72,144]],
 [438,[90,9,63,0,132,0,153,90,0,0,0,216,75,0,48,63,147,90,108,108,12,0,60,90,132,63,75,84,72,144]],
 [439,[0,115,54,9,132,0,219,0,0,7,0,216,78,0,60,54,145,91,108,108,0,34,47,82,132,51,88,84,72,144]],
 [440,[18,82,70,0,132,0,220,12,0,0,0,216,82,0,60,58,142,92,108,108,12,0,60,92,132,64,76,84,72,144]],
 [441,[0,113,45,0,132,0,183,0,0,9,0,216,69,0,42,63,156,93,108,108,0,81,58,93,132,64,144,84,72,77]],
 [442,[0,110,48,0,130,0,221,31,0,10,3,216,67,0,41,65,156,94,108,108,0,43,27,96,132,65,77,84,72,144]],
 [443,[19,0,132,17,132,49,160,24,0,11,0,216,78,0,60,54,149,95,108,108,29,0,60,78,132,65,78,84,72,144]],
 [444,[0,120,108,6,132,54,126,0,0,0,0,216,78,0,48,66,150,96,108,108,0,78,0,90,132,0,144,84,72,144]],
 [445,[37,0,132,12,126,58,18,93,0,0,1,216,84,0,60,61,144,97,108,108,7,132,4,91,132,66,144,84,72,79]],
 [446,[87,0,132,2,132,0,86,84,0,14,26,216,65,0,60,67,139,98,108,108,65,9,0,96,132,2,144,84,72,144]],
 [447,[38,0,132,3,132,0,135,98,0,1,0,216,91,12,60,55,140,99,108,108,65,10,0,96,132,65,82,84,72,144]],
 [448,[0,72,80,8,128,8,224,4,0,16,0,216,92,28,60,40,140,100,108,108,0,16,60,96,132,68,80,84,72,144]],
 [449,[33,0,132,9,132,64,76,101,0,0,0,216,87,6,55,62,146,101,108,108,5,76,0,92,132,68,81,84,72,144]],
 [450,[96,3,132,6,132,75,12,99,0,0,0,216,81,0,48,69,153,102,108,108,0,78,0,96,132,6,144,84,72,144]],
 [451,[0,84,132,14,130,65,110,0,0,19,0,211,89,17,60,43,151,103,108,108,0,79,0,96,132,7,144,84,72,144]],
 [452,[0,14,132,10,132,76,104,10,0,20,0,216,80,18,46,52,156,104,108,108,0,84,60,94,132,70,144,84,72,82]],
 [453,[0,36,132,9,132,0,121,56,0,13,0,216,82,0,60,58,155,105,108,108,74,68,0,96,132,70,144,84,72,83]],
 [454,[13,0,132,24,132,0,177,58,0,22,8,216,74,0,60,58,156,106,108,108,74,0,26,82,132,71,87,84,72,140]],
 [455,[11,4,132,12,131,0,181,69,0,23,0,216,83,22,48,49,156,107,108,108,72,0,11,96,132,70,85,84,72,144]],
 [456,[0,108,60,12,132,0,180,72,0,0,0,216,84,0,48,72,156,108,108,108,0,84,0,96,132,72,84,84,72,144]],
 [457,[0,72,97,13,132,0,228,12,11,0,0,216,85,0,60,61,156,109,108,108,25,0,60,96,132,72,85,84,72,144]],
 [458,[0,11,132,14,132,60,62,60,0,26,0,216,96,36,60,36,146,110,108,108,0,132,13,96,132,73,144,84,72,85]],
 [459,[97,0,131,15,132,68,16,108,0,0,0,216,87,0,51,72,156,111,108,108,0,83,4,96,132,15,144,84,72,144]],
 [460,[0,38,132,16,132,0,176,74,0,0,0,216,88,0,52,72,156,112,108,108,68,20,0,96,132,74,86,84,72,144]],
 [461,[10,0,132,17,132,60,101,24,0,29,0,216,96,36,60,36,149,113,108,108,0,86,60,96,132,74,144,84,72,87]],
 [462,[99,0,129,18,132,63,72,57,0,0,0,216,90,0,54,72,156,114,108,108,0,30,60,96,132,18,144,84,72,144]],
 [463,[0,139,70,19,132,0,170,38,0,0,1,216,93,0,60,70,153,115,108,108,0,91,0,96,132,40,123,84,72,144]],
 [464,[8,0,132,20,132,60,104,24,0,32,0,216,96,36,60,36,152,116,108,108,0,88,60,96,132,76,144,84,72,88]],
 [465,[39,57,132,21,132,30,162,0,0,0,0,216,93,0,57,72,156,117,108,108,33,0,60,96,132,21,144,84,72,144]],
 [466,[39,58,132,22,132,61,129,0,0,0,0,216,95,0,60,71,155,118,108,108,0,34,60,96,132,22,144,84,72,144]],
 [467,[7,0,132,23,132,60,107,24,0,35,0,216,96,36,60,36,155,119,108,108,0,89,60,96,132,77,144,84,72,90]],
 [468,[0,6,132,24,132,60,72,60,0,36,0,216,96,36,60,36,156,120,108,108,0,132,18,96,132,78,144,84,72,90]]
];
if(X.length!==37)throw Error("range");
for(const [i,[d,x]] of X.entries()){
 if(d!==432+i||x.length!==T.length||x.some((v,j)=>v<0||v>T[j][1]||!Number.isInteger(v))||
    x.reduce((s,w)=>s+w,0)!==6*d-504)throw Error("bank");
 for(let v=1;v<1024;v++)if(x.reduce((s,w,j)=>s+w*par(v&T[j][0]),0)<d)throw Error("distance");
}
```
