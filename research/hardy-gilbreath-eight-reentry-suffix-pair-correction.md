# Correction: the old 241/263 pair can pass on the seven-return suffix

The prose of the [eight-return old-guard signature census](https://github.com/eliottcassidy2000/math/blob/62ba775881561d1f4088c7d4a205702049530727/research/gilbreath-hub-eight-reentry-old-guard-window-signatures.md) says neither window can pass 241 and 263 together. Its numerical table is right: the **prefix** never does, but the **suffix** does in **853,085,232** full-bank eight-return words. Specifically, the suffix row with mask 6 sums to that value. In **2,185,056** of those words the prefix also passes 199. The suffix still never passes 199, so there is no full seven-bank witness. This agrees with the [211 one-prime prefix certificate](https://github.com/eliottcassidy2000/math/blob/95a57d6c993815b602ae8184707a709488998dda/research/gilbreath-hub-211-prefix-suffix-shared-certificate.md).

An explicit eight-return physical word, in zero-based IDs of the five-block basis, is:

    68, 9, 24, 3, 84, 13, 11, 24

It passes all 173 relevant eight-permissive primes. Its first seven returns use phase 25 at 199. Its last seven use phase 198 at 241 and phase 32 at 263. The phases are computed relative to the start of each marked window; they are not required to be shared by two tests. None of this asserts the actual occurrence of a prime run.

For the count independently intersect the census diagram's full root with the two suffix roots (-1241,-1263). Intersect again with the prefix root (-199) for the 2,185,056. Use the same pair on the prefix (-241,-263) to get zero. The direct witness below uses only the [five-block basis](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). No decision diagram or count comparison is needed to refute the published sentence.

```js
(()=>{
const W=[68,9,24,3,84,13,11,24];
const O=blocks.reduce((S,B)=>S.flatMap(s=>B.map(x=>[...new Set([...s,...x])])),[[]]);
const offsets=I=>[...new Set(I.flatMap((x,i)=>O[x].map(o=>o+60060*i)))];
const phases=(I,p)=>{const U=new Set(offsets(I).map(o=>(p-o%p)%p));return Array.from({length:p},(_,i)=>i).filter(i=>!U.has(i));};
const ps=[];for(let p=2;p<=1441;p++)if(ps.every(q=>p%q))ps.push(p);
function local(p,m){
 const ok=new Uint8Array(p);for(const E of O){const bad=new Set(E.map(x=>(p-x%p)%p));for(let r=0;r<p;r++)if(!bad.has(r))ok[r]=1;}
 return ok.some((_,r)=>Array.from({length:m},(_,j)=>ok[(r+60060*j)%p]).every(Boolean));
}
let n=0;for(const p of ps.filter(p=>p>13))if(local(p,8)){n++;if(!phases(W,p).length)throw Error("full "+p);}
if(n!==173||!phases(W.slice(0,7),199).length||![241,263].every(p=>phases(W.slice(1),p).length))throw Error("marked");
console.log({W,n,a:phases(W.slice(0,7),199),b:phases(W.slice(1),241),c:phases(W.slice(1),263)});
})();
```
