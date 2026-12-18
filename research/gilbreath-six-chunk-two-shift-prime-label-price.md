# Clean shift-first endpoint: 23 prime labels at the optimal ceiling

For the [uncapped shift-first tradeoff](https://github.com/eliottcassidy2000/math/blob/87dcda282680ef6539fe4e048b83aeb0e5a7e9a8/research/gilbreath-six-chunk-uncapped-shift-erasure-optima.md), the unique clean optimum for two shifts and least prime ceiling uses shifts 80,144 and ceiling 5209. Minimizing the number of labels as a third objective gives **23 primes**. There are exactly **128** optimal banks at this landing. The lower bound has a small packing certificate independent of that enumeration.

## Thirteen compulsory labels plus ten disjoint demands

These labels are forced, each by a surviving word having precisely that one admissible prime divisor at the two named shifts under ceiling 5209:
```
17,19,41,47,71,89,151,521,593,797,1571,3217,5209
```
Remove the words they veto. Exactly 22 remain. In the remaining words, the following ten starting values have pairwise disjoint eligible prime sets:
```
17211504059,18924942779,20537312699,25367971259,26444891579,
27920926139,27934258619,28705822139,31306515899,46173091259
```
So ten further names are necessary. One attaining set of ten is
```
11,23,31,59,67,109,113,137,173,263
```
Together these make exactly 23 labels. This compares the physical prime flags, not how densely their residues fill a histogram wheel.

## Count replay

Use E, maps and pop from the [uncapped factor replay](https://github.com/eliottcassidy2000/math/blob/95d58782c67202496b5c99b970cc872dd80d0f75/research/gilbreath-six-chunk-veto-global-prime-and-shore-minima.md), up to function solve.
```js
const primes=[...maps[0].keys()].filter(p=>p<=5209);
const M=E.map(n=>primes.filter(p=>[80,144].some(h=>n+h>p&&(n+h)%p===0)));
const must=new Set(M.filter(a=>a.length===1).flat());
const rest=M.filter(a=>a.every(p=>!must.has(p)));
if(must.size!==13||rest.length!==22)throw Error('forced');
const witness=[17211504059,18924942779,20537312699,25367971259,26444891579,
27920926139,27934258619,28705822139,31306515899,46173091259].map(n=>M[E.indexOf(n)]);
if(witness.some(a=>!a.length||a.some(p=>must.has(p))))throw Error('packing');
if(new Set(witness.flat()).size!==witness.flat().length)throw Error('overlap');
const example=[11,23,31,59,67,109,113,137,173,263];
if(rest.some(a=>!a.some(p=>example.includes(p))))throw Error('upper bound');
let count=0;
function go(i,S){
 if(i===witness.length){if(rest.every(a=>a.some(p=>S.includes(p))))count++;return;}
 for(const p of witness[i])go(i+1,[...S,p]);
}
go(0,[]);
if(count!==128)throw Error('census');
```
The disjoint demands imply every optimum must choose **exactly one** label from each of the ten sets, so this counts each bank exactly once. No other profile or infinite prime window is tested.
