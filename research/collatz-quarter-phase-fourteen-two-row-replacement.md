# Two substituted rows shrink the fourteen-product quarter-phase crop

On the [original T=1 quarter-phase boards](https://github.com/eliottcassidy2000/math/blob/4b19a670d87ed83daa25eeef14c1e0700773c05a/research/collatz-quarter-phase-fourteen-fixed-profile-exact-crop.md), replacing the rows at phases **6768 and 8256** lowers the square radius to **12,454,183 on plus and 12,439,265 on minus**. All fourteen products are distinct, and one wrong whole-product report is still correctable among all twenty orders. The original fixed-menu radii were 12,932,726 and 12,871,582 respectively.

The exact replacement cell pairs are:
```
plus:  (11134367,11153125), (10820892,11150027)
minus: (11135891,11148450), (10824920,11142731)
```
I kept the other twelve products, computed the opposite parity differences still needed for every unordered pair of orders, then intersected the resulting requirements on two raw quotient signatures. The quotient profiles are constant between successive multiples of any of the twenty orders. A parity signature may occupy more than one interval, so factoring was done only after finding compatible signatures, rather than choosing a separate small product for each unfinished pair.

The new binding window is **phase 7708**, which must still supply two different products. Below the stated radius there are fewer than two products in that retained window. Thus this is an exact crop when those twelve queries keep their windows and just the selected two rows are unconstrained. This is not a lower bound over all possible fourteen-product banks.

## Replay

```js
const rows=[[297,[3289084279593,3690192118569,1684652923689,2486868601641,1885206843177,2887976440617,2085760762665,2587145561385,1183268124969,1283545084713],[[7316,146725247496819,146725247497527,3,12180830,[[12045587,12180830],[12067001,12159214],[12072426,12153750]]],[7488,150174774912084,150174774912708,2,12289359,[[12219903,12289359],[12233767,12275432]]],[7544,151297876861329,151297876861821,1,12311199,[[12289451,12311199]]],[7708,154586961140871,154586961141435,2,12454183,[[12412453,12454183],[12432874,12433727]]],[3612,72440075718780,72440075719116,1,8552722,[[8469827,8552722]]],[7224,144880151437560,144880151438232,1,12039684,[[12033551,12039684]]],[3864,77494034489949,77494034490201,1,8890397,[[8716600,8890397]]],[2392,47972497541397,47972497541553,1,6951334,[[6901193,6951334]]]],[[11134367,11153125],[10820892,11150027]]],[1227,[3288155610315,3689150196939,1684177263819,2486166437067,1884674557131,2887161023691,2085171850443,2586415083723,1182934030539,1283182677195],[[7316,146683819786953,146683819787661,3,12151788,[[12070966,12151788],[12087516,12135150],[12100969,12121659]]],[7488,150132373231932,150132373232556,2,12272584,[[12233151,12272584],[12244478,12261231]]],[7544,151255158074499,151255158074991,1,12327715,[[12269521,12327715]]],[7708,154543313684805,154543313685369,2,12439265,[[12423830,12439265],[12424682,12438412]]],[3612,72419622344244,72419622344580,1,8511019,[[8508925,8511019]]],[7224,144839244688488,144839244689160,1,12063674,[[12006230,12063674]]],[3864,77472154135719,77472154135971,1,8849656,[[8754256,8849656]]],[2392,47958952560207,47958952560363,1,6945223,[[6905315,6945223]]]],[[11135891,11148450],[10824920,11142731]]]];
for(const [rail,m,windows,extra] of rows){
 const W=m.concat(m.map(x=>x+12)), R=Math.max(...windows.map(x=>x[4]));
 if(R!==(rail===297?12454183:12439265)||m.some(x=>x%1536!==rail))throw Error('board');
 const seen=new Set(), chosen=[];
 for(const [phase,l,h,k,radius,cells] of windows){
  if(cells.length!==k||cells.some(([a,b])=>Math.max(a,b)>radius||a*b<l||a*b>=h))throw Error('old window');
  chosen.push(...cells);
 }
 chosen.push(...extra);
 for(const [a,b] of chosen){
  const P=a*b;if(a<1||b<1||a>R||b>R||seen.has(P))throw Error('physical cell');seen.add(P);
 }
 let distance=14;
 for(let i=0;i<W.length;i++)for(let j=0;j<i;j++)distance=Math.min(distance,chosen.reduce((s,[a,b])=>s+(((a*b%W[i])^(a*b%W[j]))&1),0));
 if(distance!==3||chosen.length!==14||seen.size!==14)throw Error('distance');
 // The still-pinned phase 7708 must contribute two distinct products.
 const [_,l,h,k,radius]=windows.find(x=>x[0]===7708);
 const stock=new Set(),cap=radius-1;
 for(let x=Math.ceil(l/cap);x<=Math.min(cap,Math.floor(Math.sqrt(h-1)));x++){
  const a=Math.max(x,Math.ceil(l/x)),b=Math.min(cap,Math.floor((h-1)/x));
  for(let y=a;y<=b;y++)stock.add(x*y);
 }
 if(k!==2||stock.size>=k)throw Error('binding window');
}

```
