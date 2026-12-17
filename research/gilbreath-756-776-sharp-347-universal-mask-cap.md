# 347 is the sharp prime cap for the full 30-bit Gilbreath wheel

The [reserved-prime construction](https://github.com/eliottcassidy2000/math/blob/b97b1a99aa02d711b2a0e3562e872b6b88a0fb9b/research/gilbreath-756-776-all-thirty-bit-crt-masks.md) used 30 distinct primes through 383 to realize every late mask on the union of the 756/776 hulls. Without insisting on one prime per address, the exact cap is **347**. All masks can still agree on the entire residue through 199. This concerns divisibility only.

For p>199 up through 347 each residue class contains at most two wanted sites. At cap 337 there are 22 available primes and at most seven pairwise disjoint doubletons with distinct owning primes. The replay enumerates those colored matchings. If all 30 sites were hit, assign each site to one prime that hits it. This makes at least eight disjoint doubletons with distinct prime owners, a contradiction. Smaller caps inherit the obstruction.

For sufficiency, there are 23 primes through 347. Fix these seven disjoint doubletons:
```
241:{30,512}     251:{14,516}     257:{212,726}
263:{224,750}    269:{2,540}      271:{180,722}
283:{6,572}
```
Given a mask with k wanted hits, use max(0,k−23) of those doubletons wholly inside the mask. Removing 30−k sites spoils at most 30−k of the seven, so enough survive. It remains to assign singleton primes, one per uncovered hit. There are enough unused primes by the count. Each unused prime prohibits at most four singleton addresses because it has at most two doubleton classes. Thus every group of at least five uncovered addresses collectively sees every unused prime. A group of at most four has enough neighbors as well: there are at least 16 unused primes, and any address is prohibited on at most ten primes in the entire inventory. Hall's condition holds. Set all other primes through 739 to legal classes. This proves every mask, including the zero mask, and the common early residue can be held fixed.

The dictionary here is a literal colored matching: an ordinary maximum matching can improperly reuse a prime. Testing all shared label patterns is stronger than merely forcing the 30 singleton masks. As before, none of these CRT progressions asserts simultaneous primality or a first-hit result for the Gilbreath fold.

```js
const U=[0,2,6,14,30,152,156,164,180,212,216,224,240,246,266,510,512,516,524,540,572,576,584,600,722,726,734,750,756,776];
const P=Array.from({length:538},(_,i)=>i+2).filter(n=>{
 for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;});
const C=P.filter(p=>p>199&&p<=347).map(p=>[p,[...new Set(U.map(x=>x%p))].map(r=>U.filter(x=>x%p===r)).filter(S=>S.length>1)]);
const B=x=>1<<U.indexOf(x);
if(C.length!==23||C[21][0]!==337||C[22][0]!==347)throw Error('prime cutoff');
if(C.some(([,R])=>R.length>2||R.some(S=>S.length!==2)))throw Error('fiber bound');
if(U.some(x=>C.filter(([,R])=>R.some(S=>S.includes(x))).length>10))throw Error('singleton Hall bound');
let best=0;function go(i,used,k){best=Math.max(best,k);for(let j=i;j<22;j++)for(const [x,y] of C[j][1]){
 const m=B(x)|B(y);if(!(used&m))go(j+1,used|m,k+1);
}}go(0,0,0);if(best!==7)throw Error('lower matching');
const w=[[241,30,512],[251,14,516],[257,212,726],[263,224,750],[269,2,540],[271,180,722],[283,6,572]];
if(new Set(w.flatMap(([,x,y])=>[x,y])).size!==14||w.some(([p,x,y])=>!C.find(a=>a[0]===p)[1].some(S=>S.join()===[x,y].join())))throw Error('upper matching');
```
