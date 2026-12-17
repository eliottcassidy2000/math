# One omitted prime versus two in the anchored reset test

Use the [capped prime-subsequence test](https://github.com/eliottcassidy2000/math/blob/fa1106cea460a838b213f45fb3d0181039fd4038/research/gilbreath-reset-induction-ordered-prime-subsequence-barrier.md), starting with (2,3). At each step retain a larger genuine prime no greater than 1 plus the sum of the current right edge. Count every prime strictly between consecutive retained entries as an omission. The apex target is 1, and we stop a history on its first failure. This is not the same audit as the [prime-3 merged-shelf census](https://github.com/eliottcassidy2000/math/blob/8dda9c4459a18777ad9e6c487c7ba9c1602c8660/research/gilbreath-prime-omission-frontier-for-terminal-shelf-merging.md).

- With at most one omission, there is **no bad wall through 2,999**. Throughout this finite tree, the only failed whole-interval suffix certificate is the edge ending at 37 when 31 was omitted. Its entire strict append interval is still safe: the last hole is the disallowed repeated endpoint 37. Thus the stronger *strict-reset* certificate survives at every reachable one-omission edge in the scan, not merely on the chosen prime.
- With at most two omissions, the earliest failure is at **73**, uniquely by omitting **59 and 67**. The first suffix defect is at 71, whose current reset ceiling is 87 and whose last hole is precisely 73. That hole is the actual next prime. Every prior wall height and every cap test passes.
- With at most three omissions, the known earliest failure at 31 reappears, omitting 13,17,23. These results prove minimum omission count only **in the checked endpoint range**, not at arbitrary height.

For the two-omission witness the edge at 71 begins (71,10,2,0,0,0,0,0,2,…) and ends in 1. All even drivers after the first 10 sum to 4, and the wall's final 1 gives backward acceptance radius 6. Thus the first even driver exceeds the safe radius, and the exact strict hole is 71+10−6−2=73. The actual fold at 73 ends at 3. The difference between omitting one and two primes is visible here: the first defect in the one-omission case only exposes an endpoint outside the strict append domain.

## Independent finite replay

Each state records its right edge, omitted primes, and earliest deficient prefix; all possible larger primes in the cap and remaining omission budget are visited. The cap increases only within a fixed state’s ordered next-prime choices, so once an attempted append exceeds it, every later attempted append from that state is also excluded. Exit histories cannot be used again.

```js
const scan=(X,K)=>{
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const P=Array.from({length:X-1},(_,i)=>i+2).filter(prime),Q=P.map(()=>[]);
const app=(a,q)=>{const b=[q];for(const v of a)b.push(Math.abs(b.at(-1)-v));return b;},def=a=>{let u=2;for(let j=a.length-2;j>=1;j--){if(a[j]>u)return {i:j,c:a[j],u};u+=a[j];}return null;};
Q[1].push({a:[3,1],o:[],first:null});
const hits=[],stats=[],defects=[];
for(let i=1;i<P.length;i++){
 for(const z of Q[i])for(let j=i+1;j<P.length&&z.o.length+j-i-1<=K;j++){
 const q=P[j],cap=z.a.reduce((s,x)=>s+x,1);if(q>cap)break;
 const a=app(z.a,q),o=z.o.concat(P.slice(i+1,j)),bad=a.at(-1)!==1;
 if(bad){hits.push({q,o,a,prev:z.a,cap,first:z.first,adjacent:j===i+1});continue;}
 Q[j].push({a,o,first:z.first??(def(a)?q:null)});
 }
 for(const {a,o} of Q[i])if(o.length===K){const f=def(a);if(f){const S=a.reduce((s,x)=>s+x,0),h=S-2*f.u-1;defects.push([a[0],o,h]);}}stats.push([P[i],Q[i].length]);
}
return {hits,stats,defects};};
const a=scan(3000,1),b=scan(74,2),c=scan(32,3);
if(a.hits.length||JSON.stringify(a.defects)!=="[[37,[31],37]]"||
   a.stats.reduce((s,v)=>s+v[1],0)!==90108)throw Error("one deletion");
if(b.hits.length!==1||b.hits[0].q!==73||b.hits[0].o.join()!=="59,67"||
   b.hits[0].cap!==87||b.hits[0].first!==71||b.hits[0].a.at(-1)!==3||
   !b.hits[0].adjacent)throw Error("two deletions");
if(c.hits.length!==1||c.hits[0].q!==31||c.hits[0].o.join()!=="13,17,23")throw Error("three deletions");
```
