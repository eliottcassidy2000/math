# The moving-root six-slope segment is exact from distance 432 to 468

For the stabilized 30-wrap **absolute parity-incidence** code on either moving-root rail, the exact minimum number of cells is
    
    n(d)=6d−504,   432≤d≤468.

The [seven-slope result](https://github.com/eliottcassidy2000/math/blob/680b847922483fa68b3df300b402b30083d7f2ef/research/collatz-thirty-wrap-stock-seven-slope-exact-fixed-and-moving-ranges.md) supplied the six-slope lower bound and its crossing at 468. The missing piece was attainability, especially at odd distances: the integral bank below attains it at every integer in the interval, with no parity surcharge on this segment. This is not the raw single-hidden-order decoder and not a claim about the earlier fixed radius.

## The exact lower bound and its mandatory stocks

Use the same twelve half-weight cuts as the earlier lower bound (128 occurs twice). Each product mask hits at most two of the twelve, except that the five masks 144,208,386,530,584 hit four. The five stocks are 108,108,132,84,72, totaling 504. Thus 12d≤2n+2·504. Equality forces exhausting all five of those stocks and puts every positively weighted cut exactly at distance d. The independent [mask-584 shortage bound](https://github.com/eliottcassidy2000/math/blob/5266bc12de21947e80c24e2906e05a922ebadbe6/research/collatz-moving-root-finite-capacity-540-and-mask-shortage-surcharge.md) is n≥5d−72; it exceeds 6d−504 for d<432, while 7d−972 exceeds 6d−504 for d>468. Hence this is the entire possible interval of sharpness for the six-slope line.

## Exact realization

Each row of RUNS gives a starting integer vector and an integer change per unit distance. For each interval, capacities and all 1,023 distance inequalities are affine, so checking the two endpoints proves every intervening integer. The moving-root [product-stock lift](https://github.com/eliottcassidy2000/math/blob/e05c5d47fe62c71e0f1b254aee406e725903a424/research/collatz-moving-root-exact-thirty-wrap-stock-horizon-192.md) realizes the prescribed number of distinct products of every mask on a common progression. The symbolic lower-bound and integer replay do not rely on floating-point solver output.

```js
const stock=[[1,4920],[16,4392],[8,3252],[32,2976],[256,2208],[64,1296],[2,984],[4,648],[128,444],[512,96],[144,108],[520,144],[18,132],[80,144],[768,144],[36,216],[257,132],[10,108],[260,96],[72,60],[584,72],[3,132],[530,84],[96,156],[208,108],[5,132],[9,264],[48,252],[258,60],[386,132]];
const W=[1,2,4,8,16,32,64,128,128,256,512,895], sat=new Set([144,208,386,530,584]);
const RUNS=[
[432,433,[84,0,72,12,0,0,0,0,84,0,108,144,0,60,132,216,84,84,84,60,72,132,84,132,108,132,0,72,0,132],[1,5,-72,-12,0,5,70,1,1,3,0,-2,1,-11,0,0,0,2,0,0,0,-73,0,7,0,0,73,6,1,0]],
[434,435,[85,0,70,14,0,0,0,1,86,0,108,144,2,61,134,216,83,85,85,60,72,131,84,133,108,132,3,71,0,132],[1,4,0,-9,0,0,0,2,1,3,0,-3,0,-6,1,0,0,2,-1,0,0,-2,0,7,0,0,2,3,1,0]],
[436,437,[86,0,68,16,0,0,0,2,88,0,108,144,4,62,136,216,82,86,86,60,72,130,84,134,108,132,6,70,0,132],[1,0,0,-2,0,0,0,1,1,1,0,0,1,-1,0,0,1,1,0,0,0,-1,0,2,0,0,0,1,0,0]],
[438,441,[87,0,66,18,0,0,0,3,90,0,108,138,6,63,144,216,75,87,87,60,72,129,84,135,108,132,15,69,0,132],[-15,0,4,-6,0,0,0,4,1,14,0,2,1,-3,-15,0,19,-1,-3,0,0,1,0,4,0,0,-4,3,0,0]],
[441,444,[42,0,78,0,0,0,0,15,93,42,108,144,9,54,99,216,132,84,78,60,72,132,84,147,108,132,3,78,0,132],[16,0,-6,8,0,0,0,-3,1,-14,0,0,1,4,15,0,-18,2,4,0,0,-2,0,-3,0,0,5,-4,0,0]],
[445,446,[101,0,56,7,0,0,1,4,97,12,108,144,13,58,133,216,79,94,93,59,72,113,84,148,108,132,20,74,8,132],[-10,0,0,19,0,0,-1,3,1,-10,0,0,1,9,11,0,0,-1,-2,1,0,10,0,-9,0,0,1,-9,-8,0]],
[447,448,[93,0,49,24,1,0,0,8,99,8,108,144,15,67,139,216,81,98,93,58,72,117,84,142,108,130,26,65,1,132],[-1,0,3,4,-1,0,0,0,1,-4,0,0,1,1,5,0,-1,-2,-1,2,0,3,0,-2,0,2,-2,-1,-1,0]],
[449,450,[43,0,0,27,11,0,27,9,101,68,108,144,17,67,81,215,120,98,94,60,72,80,84,142,108,131,75,65,11,132],[50,0,48,3,-11,0,-27,0,1,-62,0,0,1,2,63,1,-39,1,-1,0,0,37,0,-1,0,1,-48,-2,-11,0]],
[451,452,[94,0,46,30,0,0,0,10,103,7,108,144,19,69,144,216,75,94,94,60,72,116,84,142,108,131,35,63,6,132],[0,0,-2,2,0,0,0,0,1,1,0,0,1,1,0,0,7,8,0,0,0,-2,0,0,0,1,-5,-1,-6,0]],
[453,454,[95,0,39,29,3,0,0,10,105,13,108,144,18,70,140,216,83,107,95,60,72,112,84,143,108,132,31,65,0,132],[0,0,1,5,-3,0,0,1,1,-3,0,0,4,1,4,0,0,-2,0,0,0,-1,0,0,0,0,2,-4,0,0]],
[455,456,[96,1,39,32,0,0,0,11,107,12,108,144,22,70,143,216,84,107,96,60,72,110,84,145,108,132,33,62,0,132],[0,-1,-3,4,0,0,0,1,1,0,0,0,2,2,1,0,0,1,0,0,0,-2,0,-1,0,0,3,-2,0,0]],
[457,458,[97,0,35,34,0,0,0,14,109,13,108,144,25,71,144,216,83,107,96,60,72,107,84,146,108,131,39,61,2,132],[0,0,-2,2,0,0,0,0,1,1,0,0,1,1,0,0,0,1,0,0,0,-2,0,0,0,1,2,-1,1,0]],
[459,460,[98,0,31,34,0,0,0,16,111,16,108,144,27,71,143,216,83,108,96,60,72,103,84,148,108,131,44,61,5,132],[0,0,-1,2,0,0,0,0,1,0,0,0,1,1,1,0,-1,0,0,0,0,-1,0,0,0,1,2,-1,1,0]],
[461,462,[99,0,29,34,0,0,0,17,113,18,108,144,29,71,143,216,82,108,96,60,72,100,84,150,108,132,48,61,8,132],[0,0,-2,2,0,0,0,1,1,0,0,0,1,1,1,0,-1,0,0,0,0,-1,0,0,0,0,3,-1,1,0]],
[463,464,[102,0,26,28,1,0,0,22,115,20,108,143,31,69,144,216,79,108,96,58,72,97,84,156,108,129,56,63,11,132],[-2,0,-2,8,-1,0,0,-2,1,0,0,1,1,3,0,0,1,0,0,2,0,-1,0,-4,0,3,0,-3,1,0]],
[465,466,[101,0,22,32,1,0,0,22,117,23,108,144,33,70,142,216,80,108,95,60,72,93,84,155,108,132,59,62,15,132],[0,0,-1,4,-1,0,0,0,1,-1,0,0,1,2,2,0,-1,0,1,0,0,0,0,-1,0,0,2,-2,0,0]],
[467,468,[102,0,20,34,0,0,0,24,119,23,108,144,35,71,144,216,79,108,96,60,72,92,84,156,108,131,63,61,16,132],[0,0,-2,2,0,0,0,0,1,1,0,0,1,1,0,0,-1,0,0,0,0,-2,0,0,0,1,3,-1,2,0]]
];
const p=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
if(stock.reduce((s,[a,n])=>s+Number(sat.has(a))*n,0)!==504 ||
   stock.some(([a])=>W.reduce((s,v)=>s+p(a&v),0)!==2+2*Number(sat.has(a))))
 throw Error("lower bound");
const covered=new Set();
for(const [lo,hi,x,u] of RUNS){
 for(const d of [lo,hi]){
   const y=x.map((z,i)=>z+(d-lo)*u[i]);
   if(y.some((z,i)=>!Number.isInteger(z)||z<0||z>stock[i][1])||
      y.reduce((s,z)=>s+z,0)!==6*d-504)throw Error("stock "+d);
   for(let v=1;v<1024;v++)
     if(y.reduce((s,z,i)=>s+z*p(v&stock[i][0]),0)<d)throw Error("distance "+d);
 }
 for(let d=lo;d<=hi;d++)covered.add(d);
}
for(let d=432;d<=468;d++)if(!covered.has(d))throw Error("coverage");
```

At the transition d=432 the mask-584 shortage and the six-slope bound agree (2,088 cells); at d=468 the six- and seven-slope bounds agree (2,304 cells). The five mandatory stocks mark the change in the reason cells are needed, not just a rounded change in the length. This is a local finite decoding theorem and does not constrain Collatz escape.

The [exact stock dilation](https://github.com/eliottcassidy2000/math/blob/cffa2bfb03418611cfd20e8b8dc066bf0c4b0cc1/research/collatz-widened-moving-root-exact-stock-dilation.md) also answers whether intermediate integers cost more on the D-widened board. The same inequality gives n≥6d−504D. For any integer d in [432D,468D], decompose d as a sum of D integers each equal to floor(d/D) or ceil(d/D). Add their verified vectors. Their stock is at most D times the original stock, and every nonzero difference receives distance at least d. Thus the bound is exact at **all** those integers, not just multiples of D. The identical addition argument extends the published seven-slope witnesses to (n=7d−972D) for all integers in [468D,540D]. Credit is for stabilized integer-product stock with joint CRT factorization, not a fixed small square radius.
