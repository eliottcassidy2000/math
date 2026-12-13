# Cap ten at depth 45: four all-wheel witnesses from one local splice

The [depth-46 collapse certificate](https://github.com/eliottcassidy2000/math/commit/e0040eb529a85e426af519ca8388a5c07355db0b) exhausts the exact parity candidate language on the wheel through 19. The [all-wheel lower witness](https://github.com/eliottcassidy2000/math/commit/7afc1f5b973262041d35a0b2e5544298e8d52745) proves congruence sharpness at depth 45. This note independently replays the complete depth-45 census and classifies the survivors of *all* prime congruences within that audited candidate language.

| Filter at depth 45 | Marked tapes |
|---|---:|
| Required mod-4 matching and the wheel through 19 | 323812 |
| Exact integer apex 2 | 40 |
| Rejected modulo 23 | 36 |
| Rejected by any later prime | 0 |
| Survive every prime | 4 |

The final four marked tapes are four different offset sets. Each has 47 offsets spanning 292. Up to reversal there are **two**: take the base set
```
0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292
```
or replace its offset 78 by 82. They share start residue 2837941 modulo 9699690. Their reversals share start residue 6861457. A reflected tape is the offset set reflected about 146, then sorted. No starting residue is claimed to give a block of actual consecutive primes. Any of the four would occur on consecutive primes under the [same admissible affine-forms argument as for height three](https://github.com/eliottcassidy2000/math/commit/8c8d048819d59f92f92bf43e05e28140d20b24a8).

## Why the splice disappears at precisely cut three

Moving the single interior point four units swaps raw gaps 6 and 10 and preserves its mod-4 mark. In normalized heights, the minimal window containing the entire possible three-step effect is
```
(3,2,2,2,4,3,1,2)  vs  (3,2,2,4,2,3,1,2).
```
Writing D for unsigned forward differences, their cut-one windows differ at one position, cut two at two positions; both have the same cut-three window (1,2,1,0,0). Thus the splice and its reverse synchronize by the third cut regardless of exterior, and cannot be told apart by any later integer difference row. Translation of the normalized window and positive scaling preserve this local identity, whenever both resulting top windows are nonnegative. On the two audited cap-ten tapes the moved prime label is genuine tracking data, neither a cyclic rotation nor a merely modular sign discrepancy.

## Reproducing the census

Use the complete wheel enumerator in the depth-46 certificate. Replace its terminal call by `stats(15)`; inside its `evaluate`, after evaluating the apex over the integers, record the following only when that apex is 2. The two nested loops in the linked enumeration count each marked residue tape once.
```javascript
const offsets = P.map(x=>x-P[0]);
const firstBlockingPrime =
  [23,29,31,37,41,43,47].find(p=>new Set(offsets.map(x=>x%p)).size===p)||0;
console.log(P[0], firstBlockingPrime, offsets);
```
No prime bigger than the 47-position tape can be covered. Four output rows have zero blocking prime. The quoted numbers and the splice comparison were checked directly. This adds structure to the sharp cap-ten witness set; it does not generalize binary collapse to larger starting gaps.
