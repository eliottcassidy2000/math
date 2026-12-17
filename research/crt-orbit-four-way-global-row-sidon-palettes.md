# A compulsory complement turns four-way repair into a Sidon palette

Use the [orbit-selective torsion repair model](https://github.com/eliottcassidy2000/math/blob/a28557dac998d25e71bdc11b5f4f32c63783aa4c/research/crt-orbit-three-way-repair-partition-free-palettes.md), now with at most four summands per prime and a compulsory **global** probe. Each orbit gets a binary column (1,x), with x in the d-dimensional cube. The all-ones row is the first coordinate, so the entire bank has d+1 reads.

**Exact distinction.** For four distinct labels:
- Over every odd prime, the columns fail precisely when one unordered pair sum of binary vectors, as an ordinary *integer* vector, equals another.
- Over 2, the columns fail precisely when the XOR of the four labels is zero.

Proof: translate one of the four cube vertices to 0 by flipping the corresponding cube coordinates. Each flip is an integral invertible row operation on the augmented columns (subtract that bit row from the all-ones row). Now subtract the column of 0 from the other three; independence becomes linear independence of three binary vectors. By the three-way criterion, odd dependence is exactly that one is the disjoint union of the other two, i.e. that there is an equality between opposite pair sums including 0. Undoing coordinate flips preserves any equality of pair sums, since both sides have two summands. Modulo 2 the three difference vectors are dependent exactly when their XOR vanishes. This explains the [unit-minor observation for a common all-ones row](https://github.com/eliottcassidy2000/abstract-structures/blob/16d2114acb40f2772f01bc8fa117ee6e7eb414e4/abstract-concepts/orbit-selective-complement-four-prime-rank-binary-code.md): when there is binary independence there cannot be an integer pair-sum collision. The distinction is already visible for {000,110,101,011}, which has binary dependence but integer-augmented determinant of magnitude 2.

## Complete palettes

If every quartet has its own odd prime, the optimal palette is exactly an ordinary integer [binary B₂ sequence](https://doi.org/10.1016/0022-314X(72)90052-2). A pair-sum collision involving a repeated vertex would force all the vertices appearing there to agree coordinatewise, so the usual convention allowing repeated summands makes no difference. By contrast, enforcing the binary constraint on every quartet gives a [Sidon set in the elementary abelian 2-group](https://www.aimsciences.org/article/doi/10.3934/amc.2023054). The latter is an alphabet comparison or a robust requirement, not a claim that one prime 2 can encode many separate supports.

| Total reads, including the global row | Complete odd supports | Every quartet binary-independent |
|---:|---:|---:|
| 3 | 3 | 3 |
| 4 | 5 | 4 |
| 5 | 7 | 6 |
| 6 | 12 | 7 |

In particular with six reads the odd profile fits twelve labels and the binary-universal profile fits only seven. If the actual arithmetic profile contains the complete odd quartet demands and also **one** dyadic support of size at most four, the odd palette has no extra budget penalty for t≥4. Any odd palette of size at least five has affine binary dimension at least three (an affine plane has only four vertices), so some four of its labels are binary-independent. Assign them to that one dyadic support and leave the remaining odd demands unchanged. For t=4 the four vertices 0,e1,e2,e3 suffice with the necessary three bit rows. This uses that there is only one prime 2.

The replay exhausts palettes containing zero (arbitrary palettes can be flipped to contain zero). It adds a vertex only if none of its fresh pair sums repeats an earlier one. The sum keys are base-three encodings without carries on the odd side, XOR on the binary side. The two sides can therefore be compared without determinants or field enumeration. This is a statement about orbit-selective reads, not a realization of all these probes by physical runner times.

```js
function census(d,p){
 const n=1<<d;
 function s(a,b){if(p===2)return a^b;let v=0;for(let i=d-1;i>=0;i--)v=3*v+(a>>i&1)+(b>>i&1);return v;}
 let best=0,count=0,witness=[];
 function dfs(A,U,min){
  if(A.length+n-min<best)return;
  if(A.length>best){best=A.length;count=0;witness=A.slice();}
  if(A.length===best)count++;
  for(let a=min;a<n;a++){
   if(A.length+n-a<best)break;
   const keys=A.map(b=>s(a,b));if(keys.some(x=>U.has(x)))continue;
   keys.forEach(x=>U.add(x));dfs([...A,a],U,a+1);keys.forEach(x=>U.delete(x));
  }
 }
 dfs([0],new Set(),1);return {best,count,witness};
}
const table=[];
for(let d=2;d<=5;d++){const a=census(d,3),b=census(d,2);table.push([a.best,b.best]);}
if(JSON.stringify(table)!=="[[3,3],[5,4],[7,6],[12,7]]")throw Error("palette");

```
