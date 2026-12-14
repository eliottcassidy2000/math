# A prime-wheel ceiling for entries that retain the maximum in their cone

Let \(a_j=(p_{j+1}-p_j)/2-1\) on consecutive odd primes starting after 3. Iterate absolute differences and write \(\Delta^r a_j\) for depth r. The *local cap* of a cell is \(H=\max(a_j,\ldots,a_{j+r})>0\). An entry which still equals H has a backward cone of height at most \(O(\log(2+H))\), **unconditionally for the actual primes**. The proof gives a sharper residue-dependent bound below. It does not bound the entire depth at which entries larger than one can occur.

## Why an exact maximum exposes the top row

All entries in this cone are in \([0,H]\), since the recurrence does not increase the maximum. Whenever two such values differ by either 0 or H, they are equal or are the pair 0,H. Thus an entire connected parent row above a \(\{0,H\}\) row is also \(\{0,H\}\), provided the child row contains at least one H: a child H provides a parent with known value 0 or H, and adjacent equalities or extreme jumps propagate that restriction from the anchor both ways. A parent H also survives as an anchor for the next upward step. Consequently \(\Delta^r a_j=H\) requires a block of **r+1 consecutive original normalized gaps**, all in \(\{0,H\}\). This is the exact converse in the capped extreme band, rather than only the usual forward invariance of two-symbol tapes.

## Sieve the exposed block with two small primes

The two unnormalized gaps are \(2\) and \(2(H+1)\). All primes in the block are in residues 1 or 2 modulo 3. A gap that is nonzero modulo 3 switches from the only possible starting residue to the other one. Thus these directed nonzero transitions alternate; multiples of 3 are just stays. This splits into three cases.

* \(H\equiv0\pmod3\). The two allowed gaps both make the same directed transition. A second such gap is impossible. The block length is at most 1.
* \(H\equiv1\pmod3\). Both gaps move, in opposite directions, so the gap word strictly alternates. The starts of its twin pairs (gaps 2) form an arithmetic progression of step \(2(H+2)\). Take the least odd prime \(\ell\nmid H+2\), and let \(\tau\in[1,\ell-1]\) be the inverse of \(H+2\) modulo \(\ell\). If the primes of the block exceed \(\ell\), the two members of every twin pair must avoid zero modulo \(\ell\). In the coordinate that gives the progression unit step, the two forbidden starts are 0 and \(-\tau\). Thus at most \(\max(\tau,\ell-\tau)-1\) consecutive starts are available. The block length is at most \(2\max(\tau,\ell-\tau)-1\), allowing a large gap at both ends.
* \(H\equiv2\pmod3\). Only the gap 2 moves, so it occurs at most once. Let \(\ell\) be the least odd prime not dividing \(H+1\) and \(\tau=(H+1)^{-1}\bmod\ell\), in \([1,\ell-1]\). With no twin gap, the length is at most \(\ell-2\) for primes exceeding \(\ell\). With a twin seam, write x for the residue at the left endpoint of that twin in the coordinate that makes the large gaps step one; the right residue is \(x+\tau\bmod\ell\). Both must be nonzero. The maximum lengths of the large-gap runs before and after the seam are \(x-1\) and \(\ell-1-(x+\tau\bmod\ell)\). If \(\tau=1\) no wrap is allowed, and the whole block is at most \(\ell-2\); otherwise it is at most \(2\ell-1-\tau\).

These are upper bounds from the two-wheel, not claims that each residue pattern occurs on primes. A different prime \(\ell\) can give a tighter bound than the least one, by the same proof. If the test prime \(\ell\) lies inside the prime block, a nonzero residue constraint may fail at that single occurrence only. For the alternating case, at most one of the disjoint twin pairs is exceptional, leaving at most two allowed runs. For the seam case, each constant-gap progression avoids all zero residues but at most one, so it has fewer than \(2\ell\) terms. In either case the elementary upper bound \(4\ell\) on block length works without assuming all primes exceed \(\ell\). Finally the least odd prime not dividing \(H+1\) or \(H+2\), as applicable, is \(O(\log(2+H))\), since otherwise their product of smaller odd primes would exceed that integer (Chebyshev's prime-product bound). This proves the local-cap theorem.

The same argument sieves any two top-row normalized gap values \(u,v\) unless **both** \(u+1,v+1\) vanish modulo 3. In the opposite-nonzero case, use the paired offset \(2(u+1)\) and the progression step \(2(u+v+2)\), choosing an odd prime not dividing either. This applies to the first difference row as follows: if original gaps have local cap B and a block of first differences belongs to \(\{0,d\}\), with \(d>B/2\) and at least one d, all the parent gaps lie in \(\{u,u+d\}\) for some \(0\le u\le B-d\). This follows by walking in one residue class modulo d inside \([0,B]\), which has room for at most two levels. When \(d\in\{B-1,B\}\) and \(d\ge2\), the smaller level is 0 or 1, so the both-stay exception cannot apply. These first-row top-band blocks consequently satisfy a logarithmic bound in B as well.

## What this does and does not remove

This directly rules out a long \(\{0,H\}\) block containing H at the **actual local cap** in a prime-gap cone, and some near-cap blocks in depth one. The general shallow blocks isolated by [Chase–Hunter–Tao, Theorem 1.6](https://arxiv.org/html/2607.08712v1) can have a value d strictly below the original cap at a depth greater than one. Their parents need not stay in two extreme states; the argument also does not rule out long zero blocks at positive depth. The [sieved-random-set preprint](https://arxiv.org/abs/2612.17568) gives another genuinely random model rather than the prime sequence, and is not used as a prime theorem here.

The mechanism takes the archive's [bounded-gap cutoff distinction](https://github.com/eliottcassidy2000/abstract-structures/commit/b96822ff66a2462966783d4654f88edcfd5af8f1) literally: the cap remains a separate mark on each cone. Dropping a cap by one in a derived row is not permission to reuse the prime wheel on that row. Next test: classify which arithmetic information survives several reverse levels in a submaximal cone, or give an explicit finite-wheel obstruction to such a classification.

## Replay

The first check compares the sharp upper bound (after the tested primes) with the exact longest finite path on the two-prime wheel for H up to 8192. The second computes 100 rows on actual normalized prime gaps below 350,000, separately retaining each cell's top-cone cap. It checks 33,760 positive cap-attaining cells. The largest positive cap-attaining depth observed is three, a finite observation only.

```js
function prime(n){if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;}
function wheel(H){
 if(H%3===0)return [3,1];
 const D=H+(H%3===1?2:1);
 let l=3;while(!prime(l)||D%l===0)l+=2;
 let t=1;while(t*D%l!==1)t++;
 const width=H%3===1?2*Math.max(t,l-t)-1:Math.max(l-2,t===1?l-2:2*l-1-t);
 return [l,width];
}
function exactWheelMaximum(H,l){
 const M=3*l,L=Array(M).fill(-1),busy=new Uint8Array(M);
 const ok=r=>r%3&&r%l;
 function dfs(r){
  if(L[r]>=0)return L[r];if(busy[r])throw Error("cycle");
  busy[r]=1;let best=0;
  for(let g of [2,2*(H+1)]){const y=(r+g)%M;if(ok(y))best=Math.max(best,1+dfs(y));}
  busy[r]=0;return L[r]=best;
 }
 let ans=0;for(let r=0;r<M;r++)if(ok(r))ans=Math.max(ans,dfs(r));return ans;
}
const demo=[];
for(let H=1;H<=8192;H++){
 const [l,b]=wheel(H),d=exactWheelMaximum(H,l);
 if(d>b)throw Error("wheel bound");
 if(H>1&&H<=12)demo.push([H,l,b,d]);
}
const N=350000,S=new Uint8Array(N+1),P=[];
for(let j=2;j<=N;j++)if(!S[j]){if(j>3)P.push(j);for(let k=j*j;k<=N;k+=j)S[k]=1;}
let A=P.slice(1).map((x,i)=>(x-P[i])/2-1), B=A.slice(),checks=0,maxDepth=0;
for(let r=0;r<100;r++){
 for(let i=0;i<A.length;i++)if(A[i]===B[i]&&B[i]>0){
  const [l,b]=wheel(B[i]);
  if(P[i]>l&&r+1>b)throw Error("prime cone");
  checks++;maxDepth=Math.max(maxDepth,r);
 }
 let row=[],cap=[];
 for(let i=1;i<A.length;i++){row.push(Math.abs(A[i]-A[i-1]));cap.push(Math.max(B[i],B[i-1]));}
 A=row;B=cap;
}
console.log({demo,checks,maxDepth});
```
