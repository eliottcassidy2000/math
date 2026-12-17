# A complete reset interval need not remain complete after appending the true next prime

The [anchored terminal reset](https://github.com/eliottcassidy2000/math/blob/86af65ed470e68d5c3633e74d04f8a54315475a8/research/gilbreath-anchored-terminal-reset-interval-and-single-marked-eight-bit-test.md) gives a certificate depending on the entire right edge. The [last-hole theorem](https://github.com/eliottcassidy2000/math/blob/43638b134e9e41a14c90efe0dca22bc103bb4148/research/gilbreath-terminal-reset-necessity-and-last-height-three-hole.md) shows exactly when a **fixed** edge resets every odd terminal through its top. It is tempting to induct by appending the genuine next prime and carrying the same completeness condition forward. The first seven levels of the anchored prime-subsequence model give a sharp counterexample to that induction hypothesis alone.

Take the prime-valued prefix
```
2,3,5,7,11,17,29,53.
```
All seven wall heights are one and its right edge is (53,24,12,6,2,2,0,1). The suffix criterion passes, giving the complete reset interval through 101. Append **59**, the genuine next prime after 53. Its wall is still one, but the new edge is (59,6,18,6,0,2,0,0,1). This edge's formal top is 93. Append **61**, the genuine next prime after 59 and far below that top. The wall is now **5**. In particular the next-prime upper inequality holds at both steps. It is the completeness condition that is lost at the first step. The last internal height-three hole is 83 by the suffix formula, while 61 lies in a different hole. The starting prefix skips primes, so this is not a counterexample to Gilbreath's conjecture. It shows a proof by this inductive state must use arithmetic of the *earlier* consecutive prefix, not just at the current transition.

## Sharp finite frontier in this model

The earliest loss of completeness with a genuinely consecutive successful append is already at depth seven, at terminal 41: (2,3,5,7,11,17,29,41), then append 43. Its next prime 47 is still safe despite the incomplete edge. The earliest terminal of a complete depth-seven prefix followed by a bad **second** genuine next-prime append is 53 above. There is another complete history at 53 with the same subsequent actual primes 59,61 but both appends succeed even though completeness is lost. Thus even the clean/unclean flag of the updated edge does not decide the next actual append.

All complete depth-seven histories that lose strict-interval completeness after a safe true next prime:
```
prefix tail after 11    next primes     new wall heights
17,29,41                43,47           1,1
17,29,53                59,61           1,5
19,31,53                59,61           1,1
17,29,59                61,67           1,3
```

To make minimality unconditional in the prime-subsequence model, enumerate only the prefixes with the unit-wall history, **without any prime cutoff**. When appending a new source endpoint, invert each absolute difference along the old right edge starting at target apex one. Each gate has at most two preimages; after the final inverse, keep precisely the increasing primes. The counts by depths 1–7 are 1,1,1,1,3,8,28. The numbers complete among those at depths 2–7 are 1,1,1,3,6,22. No complete prefix at depths through six loses strict completeness under the next consecutive prime, and none admits a second-step failure. At depth seven the table exhausts the four losses, two of which fail at the second actual prime. This uses [the exact-endpoint depth-eight inverse method](https://github.com/eliottcassidy2000/math/blob/fd2d45f6b9b759686e4c3c499c0b6dc42587ab3a/research/ramanujan-gilbreath-depth-eight-sharp-bit-audit-and-mod-eight-lift.md) for a different target.

Archive crosswalk: [prime omission versus terminal merge](https://github.com/eliottcassidy2000/math/blob/ddb9b8223e0844638053fad8ccd1dd0b6f04b1fc/research/gilbreath-prime-omission-frontier-for-terminal-shelf-merging.md) distinguishes earlier omissions from local success; [the exact first-exit transfer](https://github.com/eliottcassidy2000/math/blob/7e1011998b181fd6e525dc15a896fb2f6927fa073/research/gilbreath-integer-first-exit-transfer-fragmented-entrances.md) retains the updated state, not just whether the incoming step passed; and [the reset height envelope](https://github.com/eliottcassidy2000/math/blob/318c73e128ab7c7c03836aa1eb830653570eafb1/research/gilbreath-anchored-reset-exact-last-hole-and-height-envelope.md) distinguishes a safe top band from the actual next endpoint in an earlier hole.

## Replay
```js
const run=()=>{
const D=a=>{let R=[];for(let b=a;b.length;b=b.slice(1).map((x,j)=>Math.abs(x-b[j])))R.push(b);return R;};
const prime=n=>{if(n<2)return false;for(let x=2;x*x<=n;x++)if(n%x===0)return false;return true;};
function next(a,t){
 let s=new Set([t]);
 for(const x of D(a).map(r=>r.at(-1)).reverse()){
  const q=new Set;for(const y of s){q.add(x+y);if(x>=y)q.add(x-y);}s=q;
 }return [...s].filter(p=>p>a.at(-1)&&prime(p));
}

const edge=a=>D(a).map(row=>row.at(-1));
const nextPrime=p=>{let q=p+2;while(!prime(q))q+=2;return q;};
function comp(c,strict=false){let R=2;for(let i=c.length-2;i>=1;i--){if(c[i]>R){if(!strict)return false;return c.slice(1,i).every(x=>!x)&&c[i]===R+2;}R+=c[i];}return true;}
const app=(e,q)=>e.reduce((a,b)=>Math.abs(a-b),q);
let pre=[[2]],res=[],counts=[],first={};
for(let d=1;d<=7;d++){
 pre=pre.flatMap(a=>next(a,1).map(q=>[...a,q]));counts.push(pre.length);
 const arr=pre.map(a=>{const e=edge(a),p=a.at(-1),q=nextPrime(p),e1=edge([...a,q]),q1=nextPrime(q),S=e.reduce((s,x)=>s+x,0),h=app(e,q),h1=app(e1,q1);return {a,e,q,e1,q1,h,h1,S,old:comp(e),oldStrict:comp(e,true),newStrict:comp(e1,true),newWhole:comp(e1)};}).sort((a,b)=>a.a.at(-1)-b.a.at(-1));
 const A={completeBadGap:arr.find(x=>x.old&&x.h!==1),strictCompleteBadGap:arr.find(x=>x.oldStrict&&x.h!==1),completeNextBreak:arr.find(x=>x.old&&!x.newStrict&&x.h===1),completeNextBad:arr.find(x=>x.old&&x.h===1&&x.h1!==1),completeGapBadInner:arr.find(x=>x.old&&x.q<=x.S+1&&x.h!==1),anyNextBadInner:arr.find(x=>x.q<=x.S+1&&x.h!==1)};
 for(const [k,v] of Object.entries(A))if(v&&!first[k])first[k]=[d,v];
 if(d>1)res.push([d,arr.filter(x=>x.old).length,arr.filter(x=>x.old&&x.h===1&&!x.newStrict).map(x=>[x.a.at(-1),x.q,x.q1,x.h1]),Object.fromEntries(Object.entries(A).filter(x=>x[1]).map(([k,v])=>[k,v.a.at(-1)]))]);
}
return {counts,res,first};
};
const z=run();
if(String(z.counts)!=="1,1,1,1,3,8,28"||String(z.res.map(r=>r[1]))!=="1,1,1,3,6,22")throw "counts";
if(JSON.stringify(z.res.at(-1)[2])!=="[[41,43,47,1],[53,59,61,5],[53,59,61,1],[59,61,67,3]]")throw "loss table";
if(z.first.completeNextBad[0]!==7||z.first.completeNextBad[1].a.at(-1)!==53)throw "minimum";
```
