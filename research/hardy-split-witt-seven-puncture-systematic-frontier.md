# Seven systematic punctures: 46 exceptional masks

Extend the [six-puncture orbit census](https://github.com/eliottcassidy2000/math/blob/15368fcdfc6cc1f0fe82d3913c67bd19ac77b007/research/riemann-witt-six-puncture-systematic-exceptional-orbits.md). Delete seven words of the five-cube and systematically append three bits to the remaining 25. Exactly **118,240 labelled deletion masks, in 46 cube-isometry classes**, can lift with nine isolated marks. All other masks can lift with at most seven marks. This is only the maximum-nine decision; seven marks need not be attained on every other mask.

| Orbit size | Number of exceptional orbits |
| ---: | ---: |
| 480 | 1 |
| 640 | 1 |
| 960 | 4 |
| 1920 | 21 |
| 3840 | 19 |

## Why a single lifted shore suffices

The [eight-cube frontier](https://github.com/eliottcassidy2000/math/blob/d50c30b188c5c04c12248022fdb305deccbb2bd4/research/split-witt-eight-cube-coupled-mark-frontier.md) bounds 25-center boards by nine marks. A board on 25 centers with nine marks has eight contacts. Its shores cannot have sizes 14 or greater because such a shore completes and then at most 32−25=7 marks are possible. Thus it is 13+12. Its 13-shore cannot complete for the same reason, so it is in the unique deficient orbit verified in the six-puncture note. Fix its displayed representative A using an eight-cube isometry. The 12-shore needs all four of its possible contact-free holes, plus eight points outside the hole set. This yields exactly 14,976 partner shores from 480 choices of four independent holes.

For each of the resulting boards test all 56 three-coordinate deletion sets. An injective projection gives a deletion mask in the remaining five coordinates. Conversely every systematic nine-mark lift arises this way: the parity-preserving normalization may move the projected coordinate set and translate the retained bits, both of which are accounted for in the projection scan and five-cube orbit calculation. A parity-changing translation can first interchange the two shores if necessary. Comparing the mask's canonical translate/permutation representative avoids counting many different lifts as more than one mask. The orbit size is then the number of distinct translates and coordinate permutations of that mask.

## Exact replay

Use the [six-puncture replay](https://github.com/eliottcassidy2000/math/blob/15368fcdfc6cc1f0fe82d3913c67bd19ac77b007/research/riemann-witt-six-puncture-systematic-exceptional-orbits.md#standalone-replay), changing only the last partner walk target from 9 to 8, the injective projection size test from 26 to 25, and replacing its tail starting at the line `if(banks!==1152` with:
```js
if(banks!==14976||searches!==480||orbits.size!==46)throw Error("seven-puncture census");
const hist={};let total=0;
for(const L of orbits.values()){
 const n=new Set(mm.flatMap(p=>W.map(t=>C(L.map(x=>p[x^t]))))).size;
 hist[n]=(hist[n]??0)+1;total+=n;
}
if(JSON.stringify(hist)!==JSON.stringify({"480":1,"640":1,"960":4,"1920":21,"3840":19})||total!==118240)
 throw Error("seven-puncture orbit sizes");
```
The canonical representatives, in decimal coordinates, are:
```
0,10,13,17,22,24,27 : 480
0,1,10,12,23,24,31 : 640
0,1,10,11,12,23,24 : 960
0,1,10,11,20,23,30 : 960
0,1,10,11,22,23,28 : 960
0,1,10,15,22,27,28 : 960
0,1,10,11,12,22,23 : 1920
0,1,10,11,12,28,29 : 1920
0,1,10,11,20,22,23 : 1920
0,1,10,12,15,22,24 : 1920
0,1,10,12,15,22,25 : 1920
0,1,10,12,15,24,27 : 1920
0,1,10,12,17,22,24 : 1920
0,1,10,12,17,22,25 : 1920
0,1,10,12,17,24,31 : 1920
0,1,10,12,18,24,31 : 1920
0,1,10,12,23,25,30 : 1920
0,1,10,13,16,27,28 : 1920
0,1,10,13,19,20,24 : 1920
0,1,10,13,19,24,30 : 1920
0,1,10,14,20,23,29 : 1920
0,1,10,15,17,22,27 : 1920
0,1,10,15,18,24,31 : 1920
0,1,10,15,21,22,27 : 1920
0,1,10,15,22,27,29 : 1920
0,10,12,15,19,21,22 : 1920
0,10,12,15,19,22,25 : 1920
0,1,10,11,12,16,29 : 3840
0,1,10,11,14,22,23 : 3840
0,1,10,12,15,18,22 : 3840
0,1,10,12,15,19,22 : 3840
0,1,10,12,15,22,27 : 3840
0,1,10,12,15,25,26 : 3840
0,1,10,12,22,25,27 : 3840
0,1,10,13,14,20,23 : 3840
0,1,10,13,14,20,25 : 3840
0,1,10,13,16,19,29 : 3840
0,1,10,13,16,23,25 : 3840
0,1,10,13,16,25,30 : 3840
0,1,10,13,16,27,29 : 3840
0,1,10,13,16,27,30 : 3840
0,1,10,13,22,23,27 : 3840
0,1,10,13,22,27,28 : 3840
0,1,10,13,27,28,30 : 3840
0,1,10,15,17,19,22 : 3840
0,1,10,15,18,25,28 : 3840
```
This is the named systematic projection problem, not an unrestricted larger-cube packing bound or arithmetic descent.

## Exact suffix multiplicities

The nine-mark masks support **31,703,040 distinct named suffix assignments**. Per-mask multiplicity ranges from 48 to 3,072, a factor of 64 even though the best mark count is the same. The following table counts masks by their number of optimal lifts, not boards up to isometry.

| Named lifts per mask | Mask orbits | Labeled masks |
| ---: | ---: | ---: |
| 48 | 3 | 11520 |
| 96 | 6 | 21120 |
| 144 | 7 | 26880 |
| 192 | 13 | 25920 |
| 240 | 1 | 3840 |
| 288 | 1 | 1920 |
| 384 | 5 | 6720 |
| 576 | 5 | 11520 |
| 672 | 1 | 3840 |
| 768 | 1 | 1920 |
| 1152 | 1 | 640 |
| 1728 | 1 | 1920 |
| 3072 | 1 | 480 |

Track an orbit's decoration count d by incrementing a counter for its canonical key at each injective projection, even if that key was seen before. There are 33,024 decorations for the fixed 13-shore. Following the [six-puncture mass transport](https://github.com/eliottcassidy2000/math/blob/8bcd972b3e52efbd092c7cb0ef1c5f05e7725a6d/research/split-witt-systematic-six-puncture-eight-mark-orbits.md), there are 26,880 labeled 13-shores of this type within each parity. Here the 13-shore is the larger and can have **either** parity, so multiply decorations by 53,760, rather than 26,880 as for the 13+13 case. The 56 discarded-coordinate triples are equinumerous by position permutations. Dividing further by the orbit size o gives exactly 960d/o suffix assignments for each individual mask. There is no second count for the same assignment: the board has a unique larger shore, and for fixed suffix roles the board is exactly the graph of the assignment.

The per-orbit decoration counts d, in the order of the canonical representatives above, are:
```
1536, 768, 384, 384, 192, 384, 384, 384, 192, 1152, 1152, 384, 384, 384, 384, 1152, 384, 576, 1152, 768, 384, 384, 384, 384, 3456, 768, 1536, 384, 576, 384, 576, 2688, 576, 768, 576, 960, 576, 2304, 192, 384, 384, 384, 576, 192, 192, 576
```
They sum to 33,024; multiplying by 960 gives the total. Independently replayed using a lookup table of all 118,240 labeled masks rather than recanonicalizing each projected board. This separation distinguishes how often a mask can be repaired from whether it can be repaired at all.
