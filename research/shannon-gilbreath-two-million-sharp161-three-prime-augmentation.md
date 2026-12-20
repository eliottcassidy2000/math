# Sharp row161 at two million gaps: exact three-prime augmentation

The [million-gap exact panel](https://github.com/eliottcassidy2000/math/blob/2ddf7769d826727723f33d35572092b5dfd0c89b/research/shannon-gilbreath-million-prefix-sharp-146-one-prime-augmentation.md) Q={3,5,13,43,47,67,193,761,1223,1409} is extended to 2097152 coarse half-gap bands, with no exact raw magnitude or endpoint read. Actual row161 is binary. In the fixed-depth symbolic stream, exactly 17 new row161 cells have nonbinary alternatives, with 555 bad cylinders and 97 distinct rejection-factor lists. Their complete inclusion-minimal clauses are {151,112927}, {61,341501}, {11,1893757}, {11,17,53,521,35731,39983,1225361}. The first three are pairwise disjoint; a three-element hitting set must take one member from each, and the fourth forces 11. Thus the exact extra-test optimum relative to Q is three and all optimal additions are {11,61,151}, {11,151,341501}, {11,61,112927}, {11,112927,341501}. In particular add 11,61,151, retaining largest modulus 1409. Every earlier base row161 cell is already binary by row146. This is final-prefix pruning, not yet an independent online claim.

Bad cells (zero-based left coordinate and number of bad leaves):
```
1094274 18
1094275 18
1319782 9
1319783 9
1319790 9
1319791 9
1319814 79
1319815 79
1319818 31
1319822 79
1319823 79
1319846 21
1319847 10
1319850 21
1319851 21
1319854 42
1319855 21
```
Singleton blocks are independent. A bad leaf prescribes block choices; omitted blocks may use the actual choice. All prime factors of composite candidate positions in the prescribed blocks form exactly the rejection list. Hence the minimum hitting set is necessary and sufficient, as proved in the linked prior note.

Replay the complete streamWheel code there with:
```js
const Q=[3,5,13,43,47,67,193,761,1223,1409];
const z=streamWheel(Q,2097152,1048576,161);
if(z.best!==3||z.witnesses!==555||z.badCells.length!==17||JSON.stringify(z.minimal)!==JSON.stringify([[151,112927],[61,341501],[11,1893757],[11,17,53,521,35731,39983,1225361]]))throw Error(JSON.stringify(z));
console.log(z);
```
168820736 diagonal requests and 24865120 nonterminal pair applications. Fixture terminal prime 34136077, not an input read. Finite exact certificate, not an infinite Gilbreath deadline or global minimum over replacement panels.
