# All 144 optimal shared panels certify the unrestricted rooted seed

The [shared 23-test lower bound and 144-panel classification](https://github.com/eliottcassidy2000/math/blob/e76e009db21503a0bdee9fccde71c58a0940eac3/research/lagrange-gilbreath-shared-wheel-191-seams-and-global-two-edits.md) originally covered 191 local seams and the rooted two-edit model. The [unrestricted upgrade](https://github.com/eliottcassidy2000/math/blob/d371cdfae66f7f3b7a4f03417b75d6a58f37eb31/research/lagrange-gilbreath-optimal-shared-wheel-191-seams-unrestricted-seed.md) verified 12 members via Shannon's panel. In fact **all 144** also certify every compatible rooted tape, without an excursion or edit budget, any exact gap reads, or any named checkpoint beyond the initial prime.

## Twelve stronger rooted tests suffice

The 17-prime core is

    {3,5,7,11,13,23,29,31,37,43,47,59,67,229,313,1567,2593}.

For each choice of x∈{1409,1427}, y∈{761,1237,2251}, z∈{1223,2549}, run the exact multiway decision diagram with only the core plus x,y,z. Every one of these **20-prime rooted subpanels** gives a common entire row 110, binary row 112, and a safe leading wall. Each such subpanel sits in 12 unified 23-prime panels, corresponding to the remaining three choices {41,367,809}, {859,2153}, {1259,2137}. Those choices are needed by the joint optimization, but may be omitted for the rooted sufficiency test. Adding a test never introduces new wheel-compatible tapes. This proves all 144 joint panels at once.

There are 31,677–31,766 nonconstant raw gap entries across the 12 checks. At depth 90 each has 33 or 46 nonconstant cells; at depth 100 it has 9 or 11; at depth 110 it has exactly zero. The parent lower bound remains unconditional: 23 disjoint rejection lists from the two named subfamilies are still necessary for the unrestricted corpus, and the local witness {2593,2791} forces the modulus ceiling at least 2593. Any further joint panel at this size and ceiling would already have appeared in the two-edit classification, so the family is complete, not just a lower count.

## Replay

Use the `build` function from the linked unrestricted upgrade; replace the final assertion by:

```js
const core=[3,5,7,11,13,23,29,31,37,43,47,59,67,229,313,1567,2593];
const expected=[31679,31718,31703,31742,31727,31766,31677,31716,31700,31739,31724,31763];
const test=build();let i=0;
for(const x of [1409,1427])for(const y of [761,1237,2251])for(const z of [1223,2549]){
 const a=test(core.concat(x,y,z).sort((p,q)=>p-q));
 if(a.amb!==expected[i++]||a.stats.at(-1)[1]!==0)throw Error(a);
 // build checks every leading cell, the exact lane and cap at 110, and binary 112.
}
```

The 144 count is a finite optimum for the specified corpus, not a fixed-wheel renewal theorem.
