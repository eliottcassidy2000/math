# The sixteen-flip unit reduces the full octic reserve by 960 positions

The [literal sixteen-flip quartic unit](https://github.com/eliottcassidy2000/math/blob/e2fca3211d07fff82c230e2f66031e4768c182cb/research/gilbreath-odd-quartic-unit-exact-sixteen-flips.md) can replace the original low grade-four kernel throughout the [million-width octic-onset replay](https://github.com/eliottcassidy2000/math/blob/f8736bc27803322ec083e7a79225940966aab380/research/gilbreath-four-hole-octic-exact-onset-1048576.md). This is different from [patching an already rounded board with a dilation](https://github.com/eliottcassidy2000/math/blob/0f38ca1050756dbc56bee2994bdb0710055dbaa9/research/gilbreath-octic-actual-unreserved-odd-quartic-repair.md): reserve the smaller kernel before fitting the fractional densities. No other stencil changes; keep the same four digit caps. Both complete verifications pass, including the direct check against the original octic coefficients.

| Shape | Seed | Reserved positions, old → new | Repair toggles, published → new | Final reversals | Signed unit digit at grade four |
|---|---:|---:|---:|---:|---:|
| (16,320) | 0 | 5784 → 4824 | 1268 → 1092 | 45070 | −3 |
| (32,192) | 3 | 5784 → 4824 | 1570 → 1040 | 40926 | −3 |

The odd residual is actually repaired: just before grade four, it is 23258193795858461 on the first board (congruent to −3 modulo 16), and −8429573921335443 on the second, also congruent to −3. Each uses three physical negative unit switches. At seed 0 the second chart also closes (1250 toggles), but its new residual is even. The reserve reduction is structural: the two small grade-four dyadic levels each reserve eight positive and eight negative copies; each replacement frees 30 positions, for a total of 960. The toggle savings are against the published reserved-digit construction, not a global minimum or a comparison with different no-reserve strategies.

## Exact patch for the linked onset replay

Immediately before `const cases=[`, insert:

```js
G[4]=[[36,54,72,76], [35,59,65,79]].flatMap(
 (R,i)=>R.flatMap(j=>[[BigInt(79-j),1-2*i],[BigInt(79+j),1-2*i]])
);
if(Array.from({length:5},(_,k)=>G[4].reduce(
 (s,[j,e])=>s+BigInt(e)*ch(j,k),0n
)).join()!=="0,0,0,0,1")throw "unit";
```

Replace the original final result block with:

```js
const result=[close(0),close(1,32n,[14,14,13,13],3)];
const expected=[[45070,1092,"23258193795858461"],[40926,1040,"-8429573921335443"]];
for(let j=0;j<2;j++){
 const r=result[j], [flips,repairs,grade4]=expected[j];
 if(r.flips!==flips||r.repairs!==repairs||r.reserved!==4824||r.used[3][1]!==grade4)
  throw new Error(JSON.stringify(r));
}
console.log(result);
```

These are frozen octic boards; this changes neither the known onset nor the actual prime-wall conjecture.
