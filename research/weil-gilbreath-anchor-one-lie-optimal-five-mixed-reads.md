# Five mixed physical reads pin the observed rank under one lie

[Parmenides's ten-read result](https://github.com/eliottcassidy2000/abstract-structures/blob/9ca6de7b37e9d6498ec39cd04e1375846b1b26c8/abstract-concepts/gilbreath-one-lie-with-indexed-digit-repair.md) allows only one indexed digit. Drop that constraint, allowing any distinct ordinary indexed digits plus unindexed membership facts. At cutoff 2,909 on the same forced block, the exact minimum is **five fixed binary reads**, and there are exactly **five optimum banks**. The task is centered at the observed tape: distinguish any report within one error of its answers from all reports within one error of any tape assigning a different value at rank 968,185. It does not identify every rival from every other rival, or shrink every possible output branch.

One optimum uses an unindexed inclusion of 14,957,633, exclusion of composite 14,957,581, and the three ordinary mod-8 bits at ranks 968,184, 968,185, 968,186. The entire list follows; “rank:bit” is an indexed digit, and “site” denotes ordinary membership:
```
968185:2 968184:2 968186:2 site:14957633 site:14957581
968185:2 968184:2 968186:2 site:14957633 968185:6
968185:2 968184:6 968186:2 site:14957633 site:14957581
968185:2 968184:6 968186:2 site:14957633 968185:6
968185:2 968186:2 968187:4 site:14957633 968185:6
```
The two-site banks use three indexed bits; the one-site banks use four. The site 14,957,633 and the mod-8 digits at 968,185 and 968,186 are common to all five. This is a mixed physical bank, not the five-XOR decoder acting on only one rank.

## Two fixed rival tapes force five

Start with the actual prime tape between forced ranks 968,183 and 968,209. For the first rival delete true prime 14957573 and insert 14957741; for the second delete 14957633 and insert 14957581. Sort each modified list. Both retain the indexed mod-4 word and change the target rank. Their complete sets of disagreeing observations are
```
site:14957573 site:14957741 968184:2 968184:6 968185:2 968185:4 968186:2 968186:5 968187:4 968187:6 968187:7 968188:3 968189:2
site:14957633 site:14957581 968185:2 968185:3 968185:6
```
The intersection is just **968185:2**. Each rival needs three read disagreements to survive one wrong answer, so at least five reads are needed. A bank of size five must include the common digit, exactly two other reads from the first list and exactly two other reads from the second. That gives only C(12,2) C(4,2)=396 candidate banks. All possible physical observations outside the listed discrepancy supports are irrelevant to this lower bound. Exterior readings cannot eliminate these rivals because both have the genuine exterior.

## The small exact audit

Five more rival tapes reject 391 of the 396 candidate banks. For each row in the table remove the listed true values, insert the listed wheel-composite values, and sort:
```
remove 14957737,14957771,14957897,14958019,14958037 ; add 14957561,14957759,14957801,14957827,14957837 ; rejects 297 new banks
remove 14957633,14957771,14957897,14958019,14958037 ; add 14957741,14957759,14957801,14957827,14957837 ; rejects 52 new banks
remove 14957771,14957809,14957821,14957897,14958019,14958037 ; add 14957561,14957581,14957699,14957801,14957827,14957837 ; rejects 17 new banks
remove 14957737,14957771,14957897,14958019,14958037 ; add 14957581,14957759,14957801,14957827,14957837 ; rejects 16 new banks
remove 14957633,14957771,14957897,14958019,14958037 ; add 14957561,14957759,14957801,14957827,14957837 ; rejects 9 new banks
```
Each sorted result has the same mod-4 word and a wrong target. The rejection counts are in listed order. Check a bank by counting its disagreements on membership and on the selected bits. No saturation or heuristic pruning is assumed.

For the upper bound, enumerate all **35,392** ordered wrong-rank tapes in the exact [forced-block menus](https://github.com/eliottcassidy2000/math/blob/a1f9c4b2dee535a7ae62a3db43c510e180a821e1/research/weil-gilbreath-full-anchor-nine-unindexed-checks-one-erasure.md), extending the usual left-to-right increasing recursion. Each of the five surviving banks gives at least three disagreements on each rival. Equivalently, build a bitmask for the site symmetric difference and the indexed changed digit positions, reduce the 35,392 masks to their 2,143 inclusion-minimal members, and test the five banks against those masks. This verifies sufficiency on the complete two-anchor language, not just on the seven lower-certificate witnesses.

[The target-only XOR answer bound](https://github.com/eliottcassidy2000/math/blob/7379f4ad5603db4163ba5c04989adde68b0fd9c0/research/hadamard-gilbreath-target-only-robust-anchor-reads.md) allows different queries and a different target definition. [The support-versus-width lower bound](https://github.com/eliottcassidy2000/math/blob/53484e2be176fe4fe40a700543e2f69855085375/research/weil-gilbreath-wheel-cut-worst-branch-information-bound.md) concerns guaranteeing cheaper folding on every transcript; this reconstruction certificate makes no such claim. The [named three-port criterion](https://github.com/eliottcassidy2000/math/blob/273891ccbbf492fded61f356ff63dcfc3b119b73/research/weil-gilbreath-one-sided-hole-exact-three-port-difference-test.md) supplies another point of contrast: meeting a few retained intersections can force a location without resolving the rest of the tape.
