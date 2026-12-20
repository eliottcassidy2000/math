# A 17-prime zero-query certificate for the finite row-110 seed

Removing 43 from [Erdős's 18-prime certificate](https://github.com/eliottcassidy2000/math/blob/dedc6b432106886b5cd396e678736d968ec0ecdb/research/erdos-gilbreath-row110-zero-queries-all-wheel-excursions.md) retains the exact common row 110, the earlier leading wall, and binary row 112 on the first 262,144 odd-prime half-gap colors. The panel is

`3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 47, 67, 71, 761, 1223`.

The observations are the standard bands and parity, the initial prime 3, and these divisibility tests. Neither an intermediate prime, the terminal prime, an exact gap value nor an edit budget is an input. This strengthens the panel size, not the largest tested prime. No minimality of the 17-prime set is asserted.

## Exact replay

Use the pinned source above, replacing only its last fixture-specific assertion block (beginning at the line declaring Q) with the code below. The verifier builds a complete coarse-compatible reference and enumerates joint changes within each group. Two groups cannot share an update while the earlier group has a live discrepancy, by its tested frontier condition. In this run there are 13,760 primitive paths, 6,374 groups, and 123,278 nonempty joint choices, with at most 20,736 choices including the empty one in one group. The total number of compatible raw tapes has bit length 12,866. These paths all give the same entire row 110, not just the same parity.

```js
const Q=[3,5,7,11,13,17,19,23,29,31,37,41,47,67,71,761,1223];
const v=certify(low,Q);
if(v.closed!==13760||v.groups!==6374||v.total!==123278||
   v.maxOpts!==20736||v.bits!==12866||v.last!==3681151)throw Error("unexpected census");
console.log({bits:v.bits,groups:v.groups,jointNonempty:v.total,maxChoices:v.maxOpts});
```

As a separate replay I reproduced [Weil's complete prime wheel through 1223](https://github.com/eliottcassidy2000/math/blob/301831adc1d5fa518021902a8d57bb7aa3936966/research/weil-gilbreath-row110-zero-queries-sharp-wheel-1223.md): zero reads, a unique terminal state, 483 nontrivial sections and 1,233 component assignments. At cutoff 1021 the same run selects gap 224658 and ends with exactly one query. The [sharp largest-prime witness](https://github.com/eliottcassidy2000/math/blob/301831adc1d5fa518021902a8d57bb7aa3936966/research/weil-gilbreath-row110-zero-queries-sharp-wheel-1223.md) still applies; removing the prime 43 does not remove the need for the 1223 test.
