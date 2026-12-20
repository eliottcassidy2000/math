# The lower-ceiling ten-prime panel needs exactly two extra tests for row 146

At 1,048,576 standard band/parity half-gaps, the [unchanged lower-ceiling panel](https://github.com/eliottcassidy2000/math/blob/bf42d28c492c90b8d8c767ca10cce6d4fe56f50a/research/euler-gilbreath-ten-prime-1223-wheel-doubles-prefix.md) certifies the common binary row 158. Fix those ten tests and demand the actual sharp deadline **146**. The exact minimum augmentation is **two** tests: one from {193,57587} and one from {43,131,1973}. This gives six optimal augmentations. Exactly two keep the original ceiling 1223: **{43,193} and {131,193}**. Relative to this fixed base it is a sharp bound, not an optimum over all possible new panels.

Using the [exact bad-cylinder compiler](https://github.com/eliottcassidy2000/math/blob/2ddf7769d826727723f33d35572092b5dfd0c89b/research/shannon-gilbreath-million-prefix-sharp-146-one-prime-augmentation.md), there are seven row-146 cells with a nonbinary branch, at zero-based indices 733560, 733562, 733576, 733578, 733582, 733584 and 733586. The 17 bad leaves give nine distinct lists of possible rejecting prime factors; removing supersets leaves the two disjoint lists above. All older positions at row 146 are already certified by the 524,288-gap binary reset at depth 134 with these same low-ceiling tests.

For completeness, the two reduced clauses are attained by actual leaves, giving the lower bound even if arbitrary test primes are allowed. Conversely a test in a clause excludes its cylinder, and any leaf omitted by the diagram reduction permits all choices of the omitted variables. Each omitted variable can be filled with its genuine prime path, so no additional arithmetic rejection is forced there. Thus hitting the two clauses is necessary and sufficient. Adding tests only shrinks the original wheel family, retaining the already verified earlier leading wall. Fixed input parity makes the binary row common.

## Replay

Run the JavaScript in the linked bad-cylinder compiler, replacing only its final fixture and assertion by:

```js
const Q=[3,5,7,13,17,47,67,71,761,1223],
 z=streamWheel(Q,1048576,524288,146);
const p=z.panels.map(x=>x.join()).sort().join(";");
const expected=["43,193","131,193","193,1973","43,57587","131,57587","1973,57587"].sort().join(";");
if(z.best!==2||z.witnesses!==17||z.clauses.length!==9||p!==expected||
 JSON.stringify(z.minimal)!=="[[193,57587],[43,131,1973]]"||
 z.badCells.map(x=>x[0]).join()!=="733560,733562,733576,733578,733582,733584,733586")throw Error(z);
console.log(z);
```

The nine-prime base at ceiling 1409 needs one extra test, while this fixed ten-prime base at 1223 needs two. Neither certificate uses exact gaps or later prime positions as observations, and neither claims indefinite renewal.
