# Four row-one flips: exact global admissibility cutoff 87

The [depth-87 construction](./gilbreath-four-row-one-flips-admissible-depth-87.md) reaches the sharp global admissibility maximum in this prescribed inverse family. Neither an admissible word nor an actual increasing prime tape can exceed 87, even with small-prime exceptions. The depth-87 word is admissible, not a verified prime tape.

Use the [120-phase extinction certificate](./gilbreath-two-lower-flips-sharp-infinite-cutoff-depth-72.md) with budget four. All phases die by move 145; only phase 7 reaches that move. The peak is 23,468 marked modular histories. Ignore positivity in the modular overapproximation and continue the modular recurrence indefinitely, including at negative exponents, just as in the two-flip proof. The unchanged odd half-gaps and the penultimate driver show that actual prime tapes can have at most three small-prime exceptions on the left. Thus any d>148 is already excluded. The remaining relaxed depths above 87 are

    88, 89, 90, 91, 92, 93, 94, 95, 96, 97, 98, 101, 102, 103, 104, 105, 107, 113, 115, 118, 127, 134.

Use [the exact least-label exception audit](./gilbreath-two-lower-flips-small-prime-exceptions-cutoff-72.md) at these depths with budget four. The five-prime wheel may fail on the last three labels only. A covering prime gives a finite bound for the leftmost prime label, and equality of any label to a sieve prime is allowed. All 26,245 positive marked paths fail the resulting translation test, including the admissibility alternative. In the depth order above the populations were

    1114, 1646, 1960, 1762, 2238, 2086, 2048, 1736, 784, 984, 2159, 824, 1384, 248, 1232, 1840, 270, 770, 296, 48, 680, 136.

## Replay

From the periodic note, set the threshold in chase to b<4. From the exception note, take exc, vals, ob and poss without modifying their definitions.

```js
const a=Array.from({length:120},(_,d)=>chase(d,145));
if(a.some(r=>r.tail.at(-1)!==0))throw Error("live modular phase");
if(a.flatMap((r,d)=>r.stop===145?[d]:[]).join()!=="7")throw Error("last phase");
if(Math.max(...a.map(r=>r.max))!==23468)throw Error("peak");
const live=[];let count=0;
for(let d=88;d<=148;d++)if(a[d%120].stop>d-4){
 live.push(d);const C=exc(d,4);count+=C.length;
 if(poss(d,C).length)throw Error("surviving translation "+d);
}
if(live.join()!=="88,89,90,91,92,93,94,95,96,97,98,101,102,103,104,105,107,113,115,118,127,134"||count!==26245)throw Error("exact audit");
```

Four flips are therefore necessary and sufficient to get past 72 in this family, and at least five are necessary to get past 87. This is not a bound on unrestricted Gilbreath trajectories.
