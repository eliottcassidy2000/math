# All six optimal seed panels have a classified sharp million-gap renewal

The [six optimal panels](https://github.com/eliottcassidy2000/math/blob/b1b63b21417198d378ecce545a4bc8bf000371c4/research/shannon-gilbreath-row110-complete-optimal-panel-families.md) for the original exact row 110 now have a complete fixed-base augmentation table at 1,048,576 gaps. The target is the sharp common binary row 146 with no exact magnitude or future prime reads. Let C={3,5,13,47,67,71,761,1223} denote the common part of the ten-test panels.

| old panel | irredundant added-prime obligations at row 146 | minimum extra tests |
|---|---|---:|
| nine tests, 761 variant | {193,57587} | 1 |
| nine tests, 1237 variant | {193,57587} | 1 |
| C plus {7,17} | {193,57587} and {43,131,1973} | 2 |
| C plus {17,43} | {193,57587} | 1 |
| C plus {43,101} | {193,57587} | 1 |
| C plus {43,1171} | {193,57587} | 1 |

Thus **11 tests with maximum 1223** suffice at row 146 using any of the last three old panels and adding 193, improving the previous 12-test construction based on the {7,17} corner. This is an upper bound for the unrestricted low-ceiling problem, not a proof that another non-inherited 10-prime panel is impossible. In each of the last three runs all six bad cylinders occur at the same three columns 733582, 733584, 733586. The second clause present in the {7,17} variant disappears when switching the small extra moduli rather than paying for an additional test.

The two nine-test rows come from the [original](https://github.com/eliottcassidy2000/math/blob/2ddf7769d826727723f33d35572092b5dfd0c89b/research/shannon-gilbreath-million-prefix-sharp-146-one-prime-augmentation.md) and [alternate](https://github.com/eliottcassidy2000/math/blob/7504dec168e3b06b99bcf8e5d18834077e3cf586/research/gilbreath-all-optimal-seed-panels-renew-and-million-aliases.md) exact replays. The earlier [two-addition classification](https://github.com/eliottcassidy2000/math/blob/9bc78afa2f1aa2d79d7c935136a719b54f1b741b/research/euler-gilbreath-million-1223-panel-sharp-146-two-tests.md) covers the first ten-test row. For the three new rows, use the linked original bad-cylinder compiler with this footer; the base binary row 134 at 524,288 is already certified for all six old panels.

```js
const C=[3,5,13,47,67,71,761,1223];
for(const pair of [[17,43],[43,101],[43,1171]]){
 const Q=[...C,...pair].sort((a,b)=>a-b);
 const z=streamWheel(Q,1048576,524288,146);
 if(z.best!==1||z.witnesses!==6||
    JSON.stringify(z.minimal)!=="[[193,57587]]"||
    JSON.stringify(z.panels)!=="[[193],[57587]]"||
    JSON.stringify(z.badCells)!=="[[733582,2],[733584,2],[733586,2]]")throw Error(z);
 console.log({pair,clauses:z.minimal,locations:z.badCells});
}
```

All compatible linked tapes are covered for the recorded finite bands. This does not guarantee an unchanged wheel will work at subsequent scales.
