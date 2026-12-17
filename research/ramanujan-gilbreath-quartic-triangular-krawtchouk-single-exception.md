# The quartic triangular shell has exactly one exceptional order

On a marked tournament tiling cube of dimension m=binom(n−1,2), the quartic Walsh shell coefficient has an integral zero **only for n=13**, when m=66 and the zero shells are j=30 and j=36. This completes the quartic comparison between the [two cubic Pell families](https://github.com/eliottcassidy2000/math/blob/408682506e326e6cea2884fe11f1fd203d592d46/research/ramanujan-gilbreath-krawtchouk-chambers-and-triangular-pell-shells.md) and the [sixth and seventh degree results](https://github.com/eliottcassidy2000/math/blob/783f2322262d19125726f205057606c1c5cee3cf/research/krawtchouk-triangular-shell-six-seven-rigidity.md). This is an all-height theorem for the marked cube, not a finite search.

Write u=m−2j. The binary Krawtchouk recurrence yields

    24 K_4(j;m) = u^4 − (6m−8)u² + 3m(m−2).

Setting this to zero and putting v=m−u²−1 gives exactly

    3(v²−1) = 2u²(u²−1).

The complete integral theorem of [Stroeker and de Weger, *On a quartic diophantine equation*](https://doi.org/10.1017/S0013091500022811) restricts |u| to 0,1,2,3,6,91. Their proof reduces the quartic to five quartic Thue equations; the nontrivial solution with |u|=91 comes from the additional (7,13) solution in their first Thue row. Testing both signs of v gives this table:

| abs(u) | abs(v) | possible m≥4 |
| ---: | ---: | --- |
| 0 | 1 | none |
| 1 | 1 | none |
| 2 | 3 | 8 |
| 3 | 7 | 17 |
| 6 | 29 | 8,66 |
| 91 | 6761 | 1521,15043 |

Among the listed dimensions, only 66 makes 8m+1 an odd square. There the u values ±6 give j=(66∓6)/2. The two shell cancellations really occur by substitution; neither is among the three cubic cancellations {26,33,40} at the same dimension. Quartic width 67 is therefore a genuine finite cutoff in this triangular family, unlike the infinite cubic Pell recurrence.

By the [strict alternating-row chamber construction](https://github.com/eliottcassidy2000/math/blob/408682506e326e6cea2884fe11f1fd203d592d46/research/ramanujan-gilbreath-krawtchouk-chambers-and-triangular-pell-shells.md), these are the erased positions of this **particular family of formal stencils**. They do not limit the sites that other Gilbreath chambers erase, do not assert prime occurrence, and do not control the prime-2 wall.

```js
const winners=[];
for(const u of [0,1,2,3,6,91]){
 const v=Math.sqrt(1+2*u*u*(u*u-1)/3);
 if(!Number.isInteger(v))throw Error("source data");
 for(const m of [u*u+1-v,u*u+1+v]){
  if(m<4||!Number.isInteger(Math.sqrt(8*m+1)))continue;
  for(const x of new Set([u,-u])){
   const j=(m-x)/2;
   if(Number.isInteger(j)&&j>=0&&j<=m&&x**4-(6*m-8)*x*x+3*m*(m-2)===0)winners.push([m,j]);
  }
 }
}
if(JSON.stringify(winners)!=="[[66,30],[66,36]]")throw Error("triangular transfer");
```
