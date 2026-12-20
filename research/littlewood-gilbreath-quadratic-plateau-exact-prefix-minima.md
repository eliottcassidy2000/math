# Exact deadlines for every live bit of a quadratic plateau register

[Gauss gives the sharp first-live deadline](https://github.com/eliottcassidy2000/math/blob/7d5cf81ea16605c60948a5f205b5eb1a56d4bb20/research/gauss-gilbreath-quadratic-plateau-first-live-rank-budget.md) from rank and balance. The same inputs in fact determine the **exact worst-case number of live bits in every numerical prefix**. This needs no fixed coefficient assignment, random sampling or simultaneous minimization of several separate prefixes.

## Split on the highest address bit

Classify a quadratic on m variables by polar rank 2k and weight sign c∈{−1,0,1}. The weight is 2^(m−1)+c·2^(m−k−1). Include constants (k=0,c=±1), even on a zero-dimensional cube. The balanced class c=0 exists if and only if m>2k. For completeness, polarizing the squared character sum gives 2^m times a character sum on the radical. The radical restriction of q−q(0) is linear. Thus the sum is zero if that linear character is nontrivial, and otherwise its magnitude is 2^(m−k). These give exactly the weights above.

Write q(x,t)=q_0(x)+t(ell(x)+b) for the highest address bit t. The two sections share a polar form of rank 2l on m−1 variables, with radical dimension d=m−1−2l. Their affine characters on that radical differ by ell restricted to the radical.

* **l=k:** the added coordinate does not increase rank exactly when ell vanishes on the radical. The sections are then either both balanced or both nonbalanced.
* **l=k−1:** the added coordinate increases rank by two exactly when ell is nonzero on the radical. The sections cannot both be nonbalanced. They can both be balanced precisely when d≥2, since this requires two distinct nonzero linear characters of the radical. One balanced and one nonbalanced is always possible when d≥1.

These two cases follow by eliminating a nonsingular block of the section's polar form, leaving the coupling between its radical and the added coordinate. In each case **any fixed section of either specified type can be extended** to a pair of allowed types: choose the other radical character according to the rule and extend their difference to a linear form on all m−1 variables. Choose b to select the sign of the other section if nonbalanced. Keep only pairs whose weights sum to the full prescribed weight.

## Exact recursion and deadlines

For each eligible section pair, a prefix of length N≤2^(m−1) sees only the first section, so take the recursively minimal count of its type. For a longer prefix, pay the entire weight of the first section and take the recursively minimal count in the indicated prefix of the second. Minimize over the finite eligible menu. This remains exact, not just a lower bound, because at most one section is seen partially; that minimizer can be extended by the preceding construction. There are O(m²) rank/type states for one prefix length: at each depth all branches use the same remaining prefix length. The least prefix length whose minimum reaches a specified toll is its sharp uniform deadline.

For a balanced rank-four register of width 32, at least 2 hits have arrived by prefix 8, at least 5 by prefix 15, and at least 10 by prefix 24. None of these three deadlines can be moved earlier from rank and balance alone. Positions here are **prefix lengths** including the final hit (one more than a zero-based index).

For a dyadic block with s fixed high bits, size 2^j and j=m−s, a compact special case is available. Without a balance requirement the least weight is zero if k≤s; otherwise it is 2^(j−1)−2^(j−(k−s)−1). For a balanced register and s≥1, the least weight is zero if k<s; otherwise it is 2^(j−1)−2^(j−(k−s+1)−1). To see sharpness simultaneously on the initial dyadic blocks, use k disjoint products pairing the k highest available coordinates with distinct lower coordinates. For balance, reserve the highest coordinate for a free linear term. Each section step can lose at most one rank pair. At the minimum section rank when k≥s, all s restriction steps lose a rank pair. In such a maximal-loss restriction, the enlarged form's radical lies inside the smaller space: in the radical-plus-added-coordinate block the coupling is nonzero, and the added coordinate of any radical vector must be zero. Iterating, the original radical is inside the final block's radical. If the original register is balanced, its character stays nontrivial on that final radical, so the block at minimum rank must be balanced. The free highest-coordinate construction attains the next-rank minimum. Any single translated block has the same minimum by translation of the input, but sums of block minima need not be jointly sharp.

This is a deterministic counter for a **known quadratic facing register** on a binary plateau. It neither forces such a register on actual primes nor makes a finite renewal infinite.

## Exact exhaustive check through five variables

```js
function weight(m,k,c){return c===0?2**(m-1):2**(m-1)+c*2**(m-k-1);}
function solve(m,k,c,N){
 const F=new Map();
 function go(m,k,c,N){
 if(N===0)return 0;if(N===2**m)return weight(m,k,c);
 const id=[m,k,c,N].join();if(F.has(id))return F.get(id);
 const h=2**(m-1), target=weight(m,k,c);let best=Infinity;
 for(let l=Math.max(k-1,0);l<=k;l++){
  const d=m-1-2*l;if(d<0)continue;
  const C=d>0?[-1,0,1]:[-1,1];
  for(const a of C)for(const b of C){
   if(l===k?(a===0)!==(b===0):((a!==0&&b!==0)||(a===0&&b===0&&d<2)))continue;
   const wa=weight(m-1,l,a),wb=weight(m-1,l,b);if(wa+wb!==target)continue;
   const v=N<=h?go(m-1,l,a,N):wa+go(m-1,l,b,N-h);best=Math.min(v,best);
  }
 }
 F.set(id,best);return best;
 }
 return go(m,k,c,N);
}
function verify(){
let checks=0;
for(let m=1;m<=5;m++){
 const n=1<<m,masks=[0]; for(let i=0;i<m;i++)masks.push(1<<i);
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)masks.push((1<<i)|(1<<j));
 const prev=Array.from({length:n},(_,x)=>masks.reduce((u,a,i)=>(a&x)===a?u|(1<<i):u,0));
 const pop=x=>{let s=0;for(;x;x&=x-1)s++;return s};
 const table=new Map();
 for(let f=0;f<1<<masks.length;f++){
  const rows=Array(m).fill(0);let h=1+m;
  for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if((f>>h++)&1){rows[i]^=1<<j;rows[j]^=1<<i;}
  let rank=0;for(let b=0;b<m;b++){
   const j=rows.findIndex((x,i)=>i>=rank&&(x&(1<<b)));if(j<0)continue;
   [rows[j],rows[rank]]=[rows[rank],rows[j]];
   for(let i=rank+1;i<m;i++)if(rows[i]&(1<<b))rows[i]^=rows[rank];rank++;
  }
  const W=[0];for(const p of prev)W.push(W.at(-1)+(pop(p&f)&1));
  const c=Math.sign(W.at(-1)-n/2),id=[rank/2,c].join(":");
  const T=table.get(id)??Array(n+1).fill(Infinity);
  for(let i=0;i<=n;i++)T[i]=Math.min(T[i],W[i]);table.set(id,T);
 }
 for(const [id,A] of table){
  const [k,c]=id.split(":").map(Number);
  for(let N=0;N<=n;N++){if(solve(m,k,c,N)!==A[N])throw Error([m,k,c,N]);checks++;}
 }
}
if(checks!==521)throw Error(checks);
}
verify();
```
