# Three non-six insertions cost nineteen deletions in the fixed 166-row bank

Following the [two-insertion budget](https://github.com/eliottcassidy2000/math/blob/c12e58bbb8ed73cdc27c99af2fe708599aa6fe23/research/gilbreath-thirteen-wheel-small-exchanges-non-six-capacity.md), fix [Brouwer's published thirteen-label, weight-six bank](https://aeb.win.tue.nl/codes/cwc/d4/a13.4.6.166H). Exactly **nineteen** original deletions are needed to insert three pairwise compatible non-six masks. Four triples attain nineteen. A budget of twenty admits **no four** such masks. This is the frontier for the number of non-six insertions; it allows additional weight-six insertions but does not bound their number or settle the global bracket.

For each new mask x define D(x) to be the originals that conflict with x. Conflicts are exactly those for which either directed difference has fewer than two labels. A compatible collection costs exactly the size of the union of its D sets, because every original outside that union can remain. The witness (7080,6938,6858) uses decimal bit masks and has union size nineteen. Each of its three masks has weight seven. Exact positive counts at the top end:

| Deletions | Pairs | Triples |
|---:|---:|---:|
| 13 | 2 | 0 |
| 14 | 10 | 0 |
| 15 | 109 | 0 |
| 16 | 546 | 0 |
| 17 | 2,024 | 0 |
| 18 | 6,406 | 0 |
| 19 | 18,623 | 4 |
| 20 | 45,487 | 58 |

We first discard any mask individually too expensive. Two can sit in the same branch only if compatible and within the pair budget. This graph alone is not a certificate: each extension updates the joint deletion union and drops candidates that exceed the budget there. Enumerating in descending index visits each admissible clique once, including all potential four-cliques. There are 3,003 candidate masks and 73,207 admissible pairs.

## Replay

Node.js, one argument: a local copy of the published plain-text bank. The 166 deletion flags fit in six 32-bit words. The witness and all counts are integer exact.

```js
const replay=undefined;
const file=require("node:fs").readFileSync(process.argv[2],"utf8");
const A=file.split(/\r?\n/).map(x=>x.trim()).filter(x=>/^[0-9a-f]+$/i.test(x))
 .join("").match(/.{4}/g).map(x=>parseInt(x,16));
const r=replay(A,20);
if(r.m!==3003||r.edges!==73207||r.hist[4]||
   String(r.hist[2].slice(13))!=="2,10,109,546,2024,6406,18623,45487"||
   String(r.hist[3])!==Array(19).fill(0).concat(4,58).join()||
   r.wit[3].n!==19||String(r.wit[3].m)!=="7080,6938,6858")throw Error("census");
console.log(r.wit);
```

No claim is made about replacing the entire seed bank, or about actual prime gaps.
