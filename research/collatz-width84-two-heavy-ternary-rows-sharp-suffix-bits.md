# Three terminal bits identify the two heavier width-84 phase checks

The [width-84 depth-66 subtree audit](https://github.com/eliottcassidy2000/math/blob/a1e2e7f5ff0aafd6846a6a95c3b8261658d6008d/research/collatz-width84-two-depth66-subtrees-two-ternary-exponent-digits.md) has sixteen rows after the shared-dyadic stage, two requiring a second ternary exponent digit. Number the positions of an 18-move suffix **from its end, starting at 1**.

- On those **16 rows**, three fixed word bits suffice without the branch label: read positions **1,4,7**. In ascending order the heavy rows are exactly the reports **010** and **001**. No two fixed suffix bits suffice; there are twelve optimal three-bit banks. If the branch label is retained, positions **7 and 18** suffice and are the unique optimal common pair with no odd-count information.
- On all **2,335 coarse survivors**, before the shared-dyadic stage, the first heavy row's entire 18-bit suffix occurs on the other branch with the same odd count but is not heavy there. Thus a suffix-only test is impossible on this larger population even if final odd count is retained. With the branch label, eight fixed suffix bits are necessary and sufficient: **1,4,7,12,13,14,16,18** is one optimal common bank. Even knowing the odd count does not lower eight.

This is a scheduling shortcut between the existing stages, not a substitute for proving the square veto or classifying new width-84 subtrees. The five-move dyadic seam and this result answer different questions: one decides a square guard, the other decides which ternary precision an already identified candidate needs.

## Exact check

For each pair consisting of a heavy row and a nonheavy row not yet distinguished by the retained labels, form the XOR of their suffixes. A set of fixed bit positions separates the rows iff its mask intersects every such XOR. A zero XOR proves impossibility. The following addon exhausts all 2^18−1 nonempty masks on the pinned replay, after it has computed `rows` and `res`.

```js
const tuples=res.map(r=>[r[0],parseInt(r[1],2),r[2],r[3][0][0].length-1]);
const wins=tuples.filter(r=>r[3]===2);
const pool2=rows.map(r=>{const w=parseInt(r.t[4].slice(-18),2);return [r.i,w,r.t[2],wins.some(v=>v[0]===r.i&&v[1]===w)?2:1]});
const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c};
const out=[];
for(const setting of [[false,false],[true,false],[true,true]])for(const xs of [tuples,pool2]){
 const [b,h]=setting,S=[...new Set(wins.flatMap(u=>xs.filter(v=>v[3]===1&&(!b||u[0]===v[0])&&(!h||u[2]===v[2])).map(v=>u[1]^v[1])))].sort((a,b)=>pc(a)-pc(b));
 let best=100,ret=[];
 if(!S.includes(0))for(let m=1;m<1<<18;m++)if(pc(m)<=best&&S.every(v=>m&v)){const n=pc(m);if(n<best){best=n;ret=[]}ret.push(m);}
 out.push([best,ret[0]??null,ret.length]);
}
if(JSON.stringify(out)!=="[[3,73,12],[100,null,0],[2,131136,1],[8,178249,12],[2,65,8],[8,146505,18]]")throw Error("bit-mask census");
```
