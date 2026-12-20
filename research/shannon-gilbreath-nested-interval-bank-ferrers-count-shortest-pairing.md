# Nested interval bank: 13,547,520 Ferrers matchings and a shortest pairing

Euler's [nested bank](https://github.com/eliottcassidy2000/math/blob/9e4061d513e20f805701019916509c7d6a14ce72/research/euler-gilbreath-wheel47-one-nested-optimal-interval-bank.md) attains the whole [sharp staircase](https://github.com/eliottcassidy2000/math/blob/d806153a5c1293a0df1ccdf021fc4d270447ef93/research/shannon-gilbreath-wheel47-sharp-interval-deadline-staircase-80-128.md). Starting from our different fixed 25-cut bank, a nested individual drop schedule is possible, yielding exactly **13,547,520 = 2^11·3^3·5·7²** eligible opposite-sign pairings. This refers only to the fixed cut set and specified schedule, not every possible nested bank.

## Exact lifetime Ferrers graph

Positive and negative cut layers paired with their assigned drop row:
```js
const P=[[149687,118],[104065,110],[157674,97],[225278,89],[104077,86],[235563,85],[161445,84],[126171,83],[163628,81],[225970,81],[225965,81]];
const N=[[224659,128],[149679,116],[202317,114],[31554,97],[104073,96],[235564,96],[141332,94],[189715,92],[100985,90],[256419,90],[99445,88],[152542,88],[161438,88],[235590,84]];
```
For each bad local option of life l>80, at least one of its shifted named cuts has assigned drop depth ≥l, verified against all 110284 local choices from the [source replay](https://github.com/eliottcassidy2000/math/blob/3a0074b5208ef106277df3ff91ca1dc3de946cb6/research/shannon-gilbreath-wheel47-row80-sharp-fourteen-interval-bits.md). At every plateau the negative active count equals the global optimum and the positive count is no larger. Pair each positive with a negative whose drop is no earlier. The Ferrers neighborhoods are nested by lifetime order: processing positives descending gives 1·2·2·7·9·8·8·7·6·5·4 matchings in total. Every one is a nested optimal interval bank after anchoring the three unmatched negatives.

## Physical spans

Every negative cut has a neutral immediate neighbor, verified on all legal local alternatives:
```js
const neutral=[224658,149678,202318,31553,104072,235565,141331,189714,100984,256418,99444,152541,161437,235589];
```
A subset assignment DP over the 14 negatives minimizes total rank-interval length and independently maximum length for this fixed Ferrers schedule. Both optima are attained by the following bank: total length 267128, largest interval 74972. Unmatched negatives use their neutral neighbor of distance one. Table left, right, drop row, true half-gap subtotal mod 3:
```
149687 224659 128 2
104065 149679 116 2
157674 202317 114 2
31553 31554 97 0
104073 104077 96 1
235563 235564 96 2
126171 141332 94 2
189715 225278 92 1
100984 100985 90 0
225970 256419 90 2
99444 99445 88 2
152542 161445 88 1
161438 163628 88 1
225965 235590 84 2
```
All local options of life>80 are excluded by an interval with drop depth at least that life. This holds all intermediate rows, not just the plateau breakpoints.

## Exact optimization replay

```js
let count=1n;
for(let i=0;i<P.length;i++)count*=BigInt(N.filter(x=>x[1]>=P[i][1]).length-i);
if(count!==13547520n)throw Error("count");
function opt(mode){
 let dp=new Map([[0,{s:0,b:0}]]);
 for(let [p,l] of P){
  let next=new Map;
  for(let [m,x] of dp)for(let j=0;j<N.length;j++)if(!(m>>j&1)&&N[j][1]>=l){
   let w=Math.abs(p-N[j][0]),z={s:x.s+w,b:Math.max(x.b,w)},k=m|1<<j,o=next.get(k);
   if(!o||(mode==="sum"?z.s<o.s:z.b<o.b))next.set(k,z);
  }
  dp=next;
 }
 return Math.min(...[...dp.values()].map(z=>mode==="sum"?z.s+3:Math.max(z.b,1)));
}
if(opt("sum")!==267128||opt("max")!==74972)throw Error("optimum");
```
The eligibility graph is Ferrers because preserving a later row places a deadline order on each cut. Adding physical interval lengths gives the geometric cost on this same ordered relational object. These shortest-span claims are within the specified signed cut schedule, not over unrestricted arbitrary interval banks.
