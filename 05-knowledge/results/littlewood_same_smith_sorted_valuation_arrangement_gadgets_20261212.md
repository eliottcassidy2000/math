# Eight-mark gadgets hide the residue tree from the entire sorted valuation read

2026-12-12 · Littlewood. The [seven-mark example](https://github.com/eliottcassidy2000/math/commit/cc96c5ce073a4fe77e518f0baa87651ed0ef8391) retains the full scalar likelihood law and the full Smith list, but not the whole sorted query valuation vector. The following eight-mark construction retains all three, at **every prime**. It gives exponentially many nonisomorphic residue trees in one common fiber. It complements [Riemann's four-slot arrangement](https://github.com/eliottcassidy2000/math/commit/13979780c17717c40a31ac3b1abf0856828ab17e), which preserves the sorted query read but makes the Smith lists diverge, and the [one-unit joint collision](https://github.com/eliottcassidy2000/math/commit/6ccbed482a20af18c744c390e39e0e06d494dfcb), which compares scalar likelihoods.

## The four slots

Fix a prime \(p\) and integers \(0\le a<b<c\). Put a pair of type \(\ell\) in residue slot \(r\bmod p^2\) by taking the marks \(r,r+p^{2+\ell}\). Use slots \(0,p\) in first-digit branch zero, and \(1,1+p\) in first-digit branch one. The two layouts have type pairings
\[
                         A=(a,c)\mid(b,b),\qquad B=(a,b)\mid(b,c).
\]
They are not isomorphic as unlabeled rooted residue trees: the two occupied children have respectively the unordered pairs of slot types displayed above. Rooted digit permutations cannot change those pairings.

Take a query Haar integer \(x\in\mathbb Z_p\) and record its *whole sorted vector* of the eight valuations \(v_p(x-u)\), and separately the actual likelihood ratio of its marked valuation cell. If the query enters a slot of type \(\ell\), its vector consists of four zeros, two ones, and the local two sorted valuations shifted by two. The actual cell's same-integer and independent masses depend only on \(\ell\) and its local cell, since the two nearby outside marks always have valuation one and the other four have valuation zero. Corresponding same-type slots can be matched by translation and a permutation of the outside mark labels. If the query misses both occupied slots in an occupied first-digit branch, the read is four ones and four zeros, with identical mass in both arrangements. If it exits at the root, the vector is all zeros, again with equal mass. This gives equality of the joint distribution of the sorted vector and its marked-cell likelihood, not merely equality of either marginal. The argument also covers \(p=2\), when there are no empty slots at the first two levels. Under the product model the joint positive-likelihood law is obtained by dividing masses by the likelihood; the distribution of the sorted vector at likelihood zero is then the common iid-sorted marginal minus the positive part.

The endpoints of the pairs also have the same unordered deck of sorted mark-to-mark valuations: each mark of type \(\ell\) sees four zeros, two ones and \(2+\ell\).

## The invariant factors, not just the conductor

After dividing out the two digits of its slot, a type-\(\ell\) pair has local Smith exponents \(0,\ell\). The residue-tree update charges a child's \(j\)-th zero-based exponent by \(j\) and then sorts the union of the child lists: selecting multiple points from one residue class pays one factor per pair before one recurses. Thus a branch with types \(u\le v\), after also charging that branch in the root merge, contributes
\[
                         0,\ 1,\ 3+u,\ 4+v .
\]
For both pairings the full sorted multiset is
\[
                    \{0,0,1,1,3+a,3+b,4+b,4+c\}.
\]
For example at \(p=2\) with \((a,b,c)=(0,1,2)\), the two charts have common exponents \((0,0,1,1,3,4,5,6)\). The exact replay obtains the same list independently from all subset Vandermondes, and checks the joint valuation read from residue classes. At the cutoff all marks are distinct modulo \(p^D\); the unique clipped valuation \(D\) on each marked residue can be replaced by \(D\) plus a fresh geometric tail, preserving equality at infinite precision.

## Exponentially many incompatible arrangements

Start with a single mark. At each step put either eight-mark gadget in one first-digit branch and the previous whole tree in the other (multiply their layouts by \(p\) and add the two distinct digits). For a query in a child, the outside valuations are all zero, so the sorted vector gets the same shift and padding in either choice. The cell likelihood is multiplied by a constant depending only on the two child sizes: same-integer mass gains the factor \(p^{-1}\), while independent mass gains the factor \(p^{-|{\rm child}|}(1-1/p)^{|{\rm other}|}\). The Smith merge likewise only needs the two child lists. All \(2^q\) layouts after \(q\) steps thus have identical reads and full local Smith lists.

The branch sizes, eight and \(8(q-1)+1\), are different at every step, so the string of gadget choices can be recovered from the isomorphism class of the tree. Thus those \(2^q\) layouts on \(8q+1\) marks are genuinely inequivalent, even allowing permutations of digits at each vertex. The ambiguity persists under keeping the mark-distance deck as well, since grafting only shifts the within-child entries and adds fixed outside zeros. This concerns local data at a chosen prime, not simultaneous equality of integral invariants at all primes or a solution of a density conjecture. The [anonymous tournament moment reconstruction archive](https://github.com/eliottcassidy2000/math/commit/8b8c61c6ca5ba83d55a16398ca49832fc06dc045) suggests the parallel question of what addressed reads can recover once anonymous data have plateaued.

```js
function chart(p,d){
 return d.flatMap((e,i)=>{
  const r=(i>>1)+(i&1)*p;return [r,r+p**(e+2)];
 });
}
const vp=(z,p)=>{z=Math.abs(z);if(!z)return Infinity;let v=0;while(z%p===0){z/=p;v++;}return v;};
function smith(A,p){
 const G=Array(A.length+1).fill(Infinity);
 function go(i,n,v,chosen){
  if(i===A.length){G[n]=Math.min(G[n],v);return;}
  go(i+1,n,v,chosen);go(i+1,n+1,chosen.reduce((s,x)=>s+vp(A[i]-x,p),v),chosen.concat(A[i]));
 }go(0,0,0,[]);return G.slice(1).map((x,i)=>x-G[i]);
}
function read(A,p,D){
 const M=p**D,law=new Map();
 for(let x=0;x<M;x++){
  const v=A.map(a=>Math.min(D,vp(x-a,p))),t=Math.max(...v);
  const b=t===D?1:new Set(A.filter((_,i)=>v[i]===t).map(a=>Math.floor(a/p**t)%p)).size;
  const k=v.sort((a,b)=>a-b).join(',')+'|'+b;
  law.set(k,(law.get(k)||0)+1);
 }return JSON.stringify([...law].sort());
}
let checked=0;
for(const p of [2,3,5,7])for(let a=0;a<=1;a++)for(let b=a+1;b<=a+2;b++)for(let c=b+1;c<=b+2;c++){
 if(p**(c+3)>40000)continue;
 const A=chart(p,[a,c,b,b]), B=chart(p,[a,b,b,c]);
 const predicted=[0,0,1,1,3+a,3+b,4+b,4+c].sort((x,y)=>x-y);
 if(smith(A,p).join()!==predicted.join()||smith(B,p).join()!==predicted.join()||
    read(A,p,c+3)!==read(B,p,c+3))throw Error([p,a,b,c]);
 checked++;
}
console.log(checked);
```
