# Short low-bit products improve the one-orientation exact nonic repair

The [one-orientation nonic checker](https://github.com/eliottcassidy2000/math/blob/99d1c30651011807791a32e98c9c3f2ef4b00df1/research/gilbreath-nonic-one-oriented-bit-bank-4546-reserved.md) uses 4,546 reserved positions and 1,850 repair toggles. Its low bits use four translated copies when the translation distance is smaller than an entire unit's width. That condition is sufficient but not necessary. For each compact grade-k−1 unit P, build (W^(2^d)−1)P, combine coefficients at coinciding sites, and reject only if a surviving coefficient is not ±1. Among valid products choose fewest sites, then shortest span. Use the four-copy fallback only when all products fail. This tests the signed slots themselves, not just the bounding interval.

Use three grade-four units from the existing [unit atlas](https://github.com/eliottcassidy2000/math/blob/8113d18485a2f736d054bda0207ca34dc6ec96c5/research/gilbreath-octic-odd-unit-on-unreserved-boards.md) and [literal unit](https://github.com/eliottcassidy2000/math/blob/e2fca3211d07fff82c230e2f66031e4768c182cb/research/gilbreath-odd-quartic-unit-exact-sixteen-flips.md) to generate the lowest quintic bits. For example, at bit two a shifted reflected unit has overlapping equal-sign sites that cancel, leaving 28 slots and payment 4. The high bank stays unchanged.

| Variant | Caps | Seed | Reserved | Toggles |
|---|---|---:|---:|---:|
| Lower reservation | 12,27,44,60,77 | 2 | **4,088** | 1,890 |
| Lower edits | 18,32,48,61,80 | 1 | **4,264** | **1,746** |

Both original coefficient checks pass at the same width 2^22, same punctures, and 196,607 final reversals. Thus one variant improves reservation by 458 at the price of 40 toggles, while the other improves both reservation by 282 and toggles by 104. These are verified constructions, not minima.

## Exact substitutions

In the linked one-orientation checker, replace the original line `if(s>=B)return Q.flatMap(([j,e])=>[[j+s,e],[j,-e]]);` (do not remove the following fallback):

```js
  const pool=[Q];
  if(k===5)for(const [a,b] of [[[36,54,72,76],[35,59,65,79]],[[56,84,132,138],[47,101,115,145]]])pool.push([a,b].flatMap((R,i)=>R.flatMap(r=>[[r,1-2*i],[-r,1-2*i]])));
  const candidates=[];for(const P of pool){
    const M=new Map;for(const [j,e] of P){M.set(j,(M.get(j)??0)-e);M.set(j+s,(M.get(j+s)??0)+e);}
    const a=[...M].filter(([j,e])=>e),min=Math.min(...a.map(([j])=>j));
    if(a.every(([j,e])=>Math.abs(e)===1))candidates.push(a.map(([j,e])=>[j-min,e]));
  }
  if(candidates.length)return candidates.sort((a,b)=>a.length-b.length||Math.max(...a.map(r=>r[0]))-Math.max(...b.map(r=>r[0])))[0];

```

Then replace the bottom witness check with:

```js
const casesToCheck=[
 [[12,27,44,60,77],2,4088,1890,"24291764061237605289115"],
 [[18,32,48,61,80],1,4264,1746,"-3634579126212588528328"]
];
for(const [caps,seed,reserved,repairs,fifth] of casesToCheck){
 const out=close(193536,0,0,1,16384,32n,caps,seed);
 if(out.reserved!==reserved||out.repairs!==repairs||out.flips!==196607||out.used[4][1]!==fifth)
  throw Error(JSON.stringify(out));
 console.log(out);
}
```
