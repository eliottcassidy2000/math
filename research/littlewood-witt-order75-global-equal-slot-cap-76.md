# The global minimum equal slot cap in the order-75 Witt test is 76

This closes the entire cap-75 box, not just its first weight. In the original depth-three model at p=5, e=2, and raw cutoff 75 in all three sectors, the least equal upper bound on the two **original** slot weights is **76**, allowing any total weight. The upper bound is attained by x^38 y^38 (x−y)^38 at total weight 114: along each of the three sector heads its vanishing order is 76, and the maximum degree on each original slot is 76.

The lower bound is a finite exact certificate. Below weight 114 use the [first-weight exclusion](https://github.com/eliottcassidy2000/math/blob/46c1bf9681cb1b9d13b34c960d18fb3eb461b308/research/littlewood-witt-order-75-first-weight-114.md). At weight 114 use [Weil's named basis and exact cap calculation](https://github.com/eliottcassidy2000/math/blob/f96f5ab55736d5b94110121fb5b7a06d364b5a29/research/weil-witt-order75-first-basis-and-sharp-slot-cap.md). Above 150 the cap-75 box has no monomials. For weights 115–150 the genuine third Witt sector has full column rank in every degree, on 126,999 opposed basis vectors across 36 homogeneous blocks. This completes the [partial cap-75 fence](https://github.com/eliottcassidy2000/math/blob/ca414d3466d6f3fbea6971390df899b5fef42af7/research/witt-order75-cap75-fence-and-triangle-symmetry.md) and the [global cap-70 lower bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f5b404f496286496cc8da66cc86e3b0245b654af/sources/hardy-witt-order75-entire-cap70-exclusion.md).

## Rank ledger

The entries below are ranks, each equal to the opposed dimension, in ascending weight from 115 to 150:
```
2956 3113 3270 3455 3594 3759
3884 4009 4160 4265 4398 4444
4490 4558 4580 4626 4584 4542
4518 4448 4398 4259 4120 3995
3824 3669 3424 3179 2944 2663
2394 2034 1674 1320 920 529
```

## Reproduction and exactness

Use the standalone replay in [Cauchy's pinned residual-map calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0f289f1020067bc432434d728a0df0901ce31fff/sources/witt-depth-three-order75-three-sector-cap50.md). In its script replace **every** literal 128 by 256, including the key-packing constants in the normalized residual matrix. This matters because a head exponent can exceed 127 in the larger range. Retain the code through the end of the scan function; replace the regression calls at the bottom by:
```js
const expected = [2956,3113,3270,3455,3594,3759,3884,4009,4160,4265,4398,4444,4490,4558,4580,4626,4584,4542,4518,4448,4398,4259,4120,3995,3824,3669,3424,3179,2944,2663,2394,2034,1674,1320,920,529];
const large=scan(75,75,150,75,true,115);
if(large.length!==36 || large.some(([n,d,k],i)=>n!==115+i||d!==expected[i]||k!==0))
 throw Error("cap-75 rank ledger differs");
console.log(JSON.stringify(large));
```

The scan uses the transported **same vectors**, not marginal dimensions. Start from opposed normal-form basis vectors whose individual original slot weights are at most 75. Expand them under genuine length-three Witt addition in the third chart; carry coefficients are calculated integrally by the ghost identities before reduction mod 5. Reduce first-tail powers by u1^10=4(u0^25 u2−R_U), retain exactly raw orders below 75, and row-reduce over F5. This is the residual map for the third vanishing condition, by independence of the leading residues in the [normal form](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8383e2be21273facf92cdd0b1a78efcfe56d2db1/sources/heraclitus-original-witt-depth-three-local-normal-form.md). All coordinate changes and basis reductions preserve total weight. On these weights individual packed exponents stay below 256, and even the highest packed coordinate (the spectator second-tail exponent) is at most 6, keeping the keys within exact JavaScript integer range. The cutoff is specific to one local exponent and raw order; it is not a bound for the whole multi-exponent profile or a global shtuka.
