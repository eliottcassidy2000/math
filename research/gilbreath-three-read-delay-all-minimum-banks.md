# Exact census of all minimum three-read-delay banks

2026-12-19. For the 32 admissible maximal cap-twelve shapes, the [global deadline calculation](https://github.com/eliottcassidy2000/math/blob/a6ac64b8f8767806a59258c7dd95412b0d31b81f/research/gilbreath-cap-twelve-maximum-shared-mode-query-prefix.md) and [independent prefix rigidity proof](https://github.com/eliottcassidy2000/math/blob/0c4c28bd5c068e58b2df9dd7f6dbd9b32d9031a5/research/littlewood-cap-twelve-delayed-phase-three-common-reads.md) show a minimum of 12 sites for three common reads before phase disclosure. The exact census is **1,024 unordered cut banks**, realized by **55,696,000 physical site sets**. This supersedes the open global-size question in the [local edit audit](https://github.com/eliottcassidy2000/math/blob/6c43c3ac32e21da987f2eeb38d5240c720d1ab28/research/gilbreath-delayed-phase-pool-local-edit-rigidity.md).

Exactly four cut classes are in *every* minimum bank: the prefix classes of representatives 90, 86, 129 and 52. They have respectively 5, 2, 5 and 5 interchangeable physical sites. No individual physical site is mandatory. There are 26 distinct cut classes total among minimum banks. This distinguishes essential abstract observations from essential sites.

**Completeness.** A successful minimum bank cannot contain equivalent cuts or a constant column: discarding one such site would contradict the 11-site exclusion. Every successful three-read prefix uses the four forced cut classes. Every continuation must distinguish each of seven pairs with mutually disjoint distinguishing domains, none served by one of these four classes. Thus choose one from each of seven domains, and then one extra from all remaining cuts. This enumerates a superset of every successful size-12 bank (choosing any representative within a cut class is safe up to complementing the answer in both modes). Deduplicate entire sorted banks, and run the exact balanced search for both deadlines and three common reads. Restore the physical multiplicity of each successful bank by multiplying its twelve class sizes. There is no collision between the physical banks restored from different cut banks.

**Replay.** Take V, pc, norm and search from Littlewood's linked replay, stopping before its declaration of all. Use the same wheel source.

```js
const all=Array.from({length:165},(_,i)=>i);const D0=[[30,31,32],[132,133,134],[6,8,11,12],[15,16,17,18,19,20,21,22,23,24,25,26],[37,39,43,46,48,49,51,54,55,56,57,59,60,61,62,64,65,68,69],[70,71,73,74,76,78,79,81,82,84,86,87,88,90,93,95,97],[152,153,156,158],[138,139,140,141,142,143,144,145,146,147,148,149],[100,103,105,107,108,110,111,112,114,115,116,119,121,122,124,125,126,128,129]];
const forced=[90,86,129,52], classes=new Set(forced.map(j=>norm(V[j])));
const D=D0.filter(g=>g.every(j=>!classes.has(norm(V[j]))))
          .map(g=>[...new Map(g.map(j=>[norm(V[j]),j])).values()]);

const VClass = [...new Map(all.filter(j=>norm(V[j])).map(j=>[norm(V[j]),j])).values()];
const mult=new Map();for(const c of V)mult.set(norm(c),(mult.get(norm(c))||0)+1);
const checked=new Set(), pass=[];
let physical=0;
function rec(i,B){
 if(i<D.length){for(const j of D[i])rec(i+1,[...B,j]);return;}
 for(const j of VClass){const vals=[...B,j].map(x=>norm(V[x])).sort((a,b)=>a-b);if(new Set(vals).size!==12)continue;
 const key=vals.join();if(checked.has(key))continue;checked.add(key);
 if(search([...B,j],3).length){pass.push(vals);physical+=vals.reduce((w,m)=>w*mult.get(m),1);}
 }
}
rec(0,forced);
const freq=new Map();
for(const B of pass)for(const m of B)freq.set(m,(freq.get(m)||0)+1);
const common=[...freq].filter(([,f])=>f===pass.length).map(([m])=>m);
if(checked.size!==106240||pass.length!==1024||physical!==55696000||
   freq.size!==26||common.length!==4||common.some(m=>!classes.has(m)))
 throw Error("global census");

```

No actual consecutive-prime realization of one of the 32 shapes, and no binary reset or Rule 30 prediction, is asserted.
