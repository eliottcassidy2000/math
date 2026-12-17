# Sharp fixed-slot fault capacity of marked prime-order orbits through 23

Use the [bad quartet table and exact cyclotomic replay](https://github.com/eliottcassidy2000/math/blob/2bad5dc536b141ead54f0390873c7b0978c8896a/research/chebotarev-marked-orbit-four-point-exceptions-orders-5-through-23.md). Let s be the largest fixed set of time slots on which every quartet distinguishes the inverse class of a primitive multiplier, uniformly over the algebraic closure and all projective charts. The table gives s, the number of extremizers, and a witness (bit j selects named time j).

## Stronger interpretation

The right invariant for correction is not necessarily s. For a chosen bank S let a(S) be the largest number of positions on which two different multiplier classes can agree after changing the two projective charts, and set a(S)≥3 for |S|≥3. Then the minimum Hamming distance across classes is exactly |S|−a(S). The maximum a(S) can be computed by bucketing relative to any named triple: fix the two roots, align their three marked points by the unique projective map, then keep **all** subsequent agreements with that same pair and alignment. Take the largest resulting bucket over triples and pairs. Three points can always be made to agree; each fourth agreement is the cross-ratio test. This is [B02 of the gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the same witness must persist across the overlaps, and storing merely a bit saying that each quartet has some collision does not preserve that witness.

In particular on a quartet-clean s-set the distance is exactly s−3, so it corrects exactly floor((s−4)/2) arbitrary erroneous reads if s≥4. Example: at order 23, characteristic 967, there are exactly 46 clean eleven-sets, giving distance eight and three-error correction. At order 13, characteristic 5, the best clean bank has exactly five slots (78 choices); thus the prior six-slot obstruction in this stricter class cannot be solved by adding a seventh *clean* slot. Longer banks permitting a small number of same-chart agreements remain a different problem.

## Results

| Orbit order | Characteristic | Largest clean bank | Number | Witness mask |
|---:|---:|---:|---:|---:|
| 11 | 23 | 5 | 187 | 79 |
| 13 | 2 | 6 | 312 | 63 |
| 13 | 3 | 6 | 312 | 63 |
| 13 | 5 | 5 | 78 | 93 |
| 13 | 53 | 6 | 338 | 215 |
| 17 | 2 | 5 | 272 | 31 |
| 17 | 13 | 6 | 272 | 605 |
| 17 | 67 | 7 | 408 | 127 |
| 17 | 101 | 6 | 1360 | 591 |
| 17 | 103 | 7 | 272 | 2419 |
| 17 | 137 | 7 | 408 | 127 |
| 17 | 271 | 7 | 136 | 1273 |
| 19 | 7 | 9 | 209 | 7759 |
| 19 | 37 | 5 | 171 | 93 |
| 19 | 113 | 7 | 513 | 381 |
| 19 | 151 | 8 | 171 | 3435 |
| 19 | 191 | 7 | 456 | 2419 |
| 19 | 229 | 9 | 38 | 22419 |
| 19 | 419 | 7 | 1482 | 1707 |
| 19 | 457 | 7 | 1482 | 1707 |
| 23 | 47 | 5 | 253 | 93 |
| 23 | 137 | 5 | 2024 | 31 |
| 23 | 139 | 6 | 6072 | 119 |
| 23 | 229 | 6 | 6831 | 543 |
| 23 | 277 | 7 | 13409 | 2461 |
| 23 | 599 | 9 | 759 | 511 |
| 23 | 643 | 9 | 253 | 5869 |
| 23 | 691 | 8 | 1012 | 19123 |
| 23 | 827 | 9 | 253 | 21973 |
| 23 | 967 | 11 | 46 | 170415 |
| 23 | 1151 | 9 | 253 | 5869 |
| 23 | 1381 | 9 | 1265 | 25183 |
| 23 | 1471 | 8 | 2530 | 891 |
| 23 | 1933 | 8 | 2530 | 891 |
| 23 | 2207 | 8 | 759 | 9081 |
| 23 | 3863 | 8 | 1771 | 4601 |
| 23 | 5657 | 8 | 759 | 9081 |

At unlisted characteristics other than the orbit order, the full orbit is clean by the cited computation. No claim about obtaining the orbit marks from splitting types.

## Reproduction

Take the cited function run(P), replacing its final good6 enumeration and console.log (and subsequent driver) with `return bad;` and the function's closing brace. The following subset recurrence is exact: a set is blocked precisely when it is one of the bad quartets or a child obtained by deleting one vertex is blocked. Increasing integer mask order processes all children before the parent. This exhausts the banks at each exceptional characteristic without enumerating combinations of possible chart changes.

```js
for(const ell of [11,13,17,19,23])for(const [p,B] of run(ell)){
  const blocked=new Uint8Array(2**ell), pop=new Uint8Array(2**ell);
  for(const b of B)blocked[b]=1;
  let best=0,n=0,wit=0;
  for(let j=1;j<blocked.length;j++){
    pop[j]=pop[j&(j-1)]+1;
    for(let a=j;a&&!blocked[j]&&pop[j]>=4;a&=a-1)
      blocked[j]=blocked[j^(a&-a)];
    if(blocked[j])continue;
    if(pop[j]>best){best=pop[j];n=0;wit=j;}
    if(pop[j]===best)n++;
  }
  console.log(ell,p,best,n,wit);
}
```
