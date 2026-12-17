# Fifth-grid sharp-margin banks: four erasures are exactly 72; three need at least 61

This continues [Heraclitus's overlap-credit proof](https://github.com/eliottcassidy2000/math/blob/eb69999dfc1ae80a25bce67dd24f8724ae97b00c/research/heraclitus-fifth-grid-two-erasure-optimum-sixty-two.md) after the two-erasure optimum was recognized as 62. Keep the same normalized /512 family and sharp fixed margins. For **four erasures at 33/512 the exact optimum is 72**. For **three erasures at 35/512 the bracket is 61–64**, improving the lower bound by one. These are fixed normalized sign-pair banks, not a general lonely-time bound.

## Why the same certificate goes one step further

Use the source note's exact support generator, bank witnesses, and residual packing rows. Once the compulsory names have been included, set a target cardinality of one above the overlap-credit bound: 71 at margin 33 and 60 at margin 35. The budget identity from that note makes each candidate either equality or one of three forms of unit expenditure:
1. One listed residual support gets one additional hit.
2. One doubly counted point is omitted.
3. One point outside the listed supports is added.

No other choice at cost one is possible. Thus the same `one` replay, previously used for the margin-36 board only, applies to these two boards as well. It checks each mode by propagating exact row demands and actual support constraints. If those leave an undetermined bit, the search recurses on both values. A candidate avoiding all current rows is checked against the original support family before it can be declared feasible.

| Margin | Erasures | Forced names | Prior overlap bound | Modes checked | Recursive nodes | Upper bank |
|---|---:|---:|---:|---:|---:|---:|
| 35/512 | 3 | 20 | 59 | 63 | 229 | 64 |
| 33/512 | 4 | 36 | 70 | 47 | 45,423 | 72 |

Both mode searches exhaust their branches without hitting the cap. Separately, I generated the 2,732 undominated residual constraints at margin 33 and obtained UNSAT for a residual bank of size 35 with a cardinality-to-SAT encoding. The overlap-credit replay is independent of that SAT solver and is the certificate here.

The proof carries the same shared-name accounting as the [physical runner erasure cut](https://github.com/eliottcassidy2000/math/blob/c98d89c5400df0a5f3da37d090561a7a1c788892/research/lonely-runner-sixteenth-physical-complements-exact-erasure-budget.md), the [conditional reserve and shared-exterior obstruction](https://github.com/eliottcassidy2000/math/blob/b22348a81224148955dcaf12e535776fbb1dbbd2/research/erdos600-order62-size30-all-pages-closed.md), and the [Gilbreath joint-shadow budget](https://github.com/eliottcassidy2000/math/blob/23701cc2fe947ab11f8b168e3f2cea5a05d07edb/research/gilbreath-thirteen-wheel-capacity-196-joint-shadow-surplus.md). The extra step is not a new numerical lower bound: it is retaining the exact *one place* the overlap budget can be spent, instead of relaxing that place into independent real marginals.

## Source-pinned exact replay

Save the source note at commit `eb69999dfc1ae80a25bce67dd24f8724ae97b00c` as a local Markdown file. Save the following as a Node.js script, then pass the Markdown path on the command line. It reruns the original upper and provenance checks with `one` on the other two boards. No external package is needed. The unchanged two-erasure board is deliberately not rerun.

```js
const fs = require("node:fs");
let s = fs.readFileSync(process.argv[2], "utf-8").split("```js\n")[1].split("```")[0];
s = s.replace("for (const [n,d,bank,B] of data){",
              "for (const [n,d,bank,B] of data.filter(x=>x[0]!==36)){");
s = s.replace("const r=(n===36?one:equality)(args,{B},d);",
              "const r=one(args,{B},d);");
s += `\nif (typeof margin !== "function") throw Error("source shape");`;
const out=[];
new Function("console",s)({log:(...args)=>out.push(args)});
const got=out.map(([n,v,upper])=>[n,v.base,v.modes,v.processed,v.nodes,v.answer,v.abort,upper]);
const expected=[[35,59,63,63,229,"0",false,64],[33,70,47,47,45423,"0",false,72]];
if(JSON.stringify(got)!==JSON.stringify(expected))throw Error(JSON.stringify(got));
console.log(got);
```
