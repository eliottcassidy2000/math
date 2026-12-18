# Minimal disclosed-outage blockers for the seven-read game

The [outage ceiling table](https://github.com/eliottcassidy2000/math/blob/1b3d53b405be301ca4ff5b9a831d006a065c6113/research/gilbreath-six-chunk-outage-prime-ceiling-breakpoints.md) tested prescribed outage sizes. The whole obstruction is a clutter: include an outage set B iff it kills the seven-read policy on the full menu and no proper subset does. A menu survives precisely when its absent shifts contain no such blocker. The original three in-play shift erasures and three hidden prime losses still apply.

| Prime ceiling | Minimal blockers by size, starting at size 1 |
|---:|---|
|179902501|10, 8, 1|
|553198523|0, 44, 53, 40, 4|
|1501899131|0, 0, 61, 347, 189, 40, 2|
|2306179223|0, 0, 0, 312, 456, 126, 11|
|4197553769 (uncapped)|0, 0, 0, 36, 452, 1000, 194, 7|

At the first seven-read ceiling, the ten singleton blockers are 2,42,54,68,144,194,222,228,270,294. At the first one-outage ceiling, every singleton is safe but 44 pairs can still kill the guarantee. At the uncapped ceiling there are only 36 four-element blockers but 1,000 six-element blockers. Higher ceilings can increase counts of inclusion-minimal blockers at larger sizes: formerly they contained a smaller blocker and were not minimal. This is different from saying the set of all failing outage sets grows; that set decreases monotonically.

## Replay addition: test only minimal candidates

Use the factor bank F and the function ready from the [ceiling-breakpoint replay](https://github.com/eliottcassidy2000/math/blob/1b3d53b405be301ca4ff5b9a831d006a065c6113/research/gilbreath-six-chunk-outage-prime-ceiling-breakpoints.md), omitting the final verification and replacing `return feasible;` by `return {ok,pc};`. Then run:
```js
function blockers(cap){
 const {ok,pc}=ready(cap,7,3,3);
 const B=[],failed=new Uint8Array(65536),counts=Array(17).fill(0);
 if(!ok(0,65535,7,3))throw Error('full menu fails');
 for(let k=1;k<=16;k++)for(let z=1;z<65536;z++)if(pc[z]===k){
  let shadow=false;
  for(let q=z;q;q&=q-1)if(failed[z^(q&-q)]){shadow=true;break;}
  if(shadow){failed[z]=1;continue;}
  if(!ok(0,65535^z,7,3)){
   failed[z]=1;counts[k]++;
   B.push(H.filter((_,i)=>z>>i&1));
  }
 }
 while(counts.length>1&&!counts.at(-1))counts.pop();
 return {B,counts:counts.slice(1)};
}
const want=[[179902501,[10,8,1]],[553198523,[0,44,53,40,4]],
[1501899131,[0,0,61,347,189,40,2]],[2306179223,[0,0,0,312,456,126,11]],
[4197553769,[0,0,0,36,452,1000,194,7]]];
for(const [c,a] of want)if(JSON.stringify(blockers(c).counts)!==JSON.stringify(a))throw Error('blocker census');
```
The shortcut is exact because a failing subset makes all supersets fail. If no immediate subset failed, then no proper subset failed either, so a negative result at the current set adds exactly one minimal blocker. This supplies the full failure predicate for arbitrary disclosed outage shapes in the finite profile.
