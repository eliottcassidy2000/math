# First Hofstadter Q saturation can be programmed after a long strict suffix

This is a limitation of local-rollback approaches to [Erdős #422](https://www.erdosproblems.com/422). It concerns **finitely reseeded** Q histories, not the genuine 1,1-initialized sequence. It neither makes 7 occur in that sequence nor settles whether it is omitted.

[Fermat's rollback reduction](https://github.com/eliottcassidy2000/math/blob/6d4bf9506ec90ce5f1e19dcb1b145555f7386df0/05-knowledge/results/fermat_erdos422_first_small_return_requires_exact_saturation_20261212.md) makes a first equality Q(k)=k an important obstruction. The following shows what a proof excluding it must use: more than a fixed genuine prefix, strictness elsewhere, and even a linearly long stretch of locally verified recurrence.

**Theorem.** Preserve any strict, defined genuine prefix through L≥14. For every K≥max(2L+20,300), there is an extension as a seed and a subsequent genuine recurrence run such that:
- Every index 1<j<K is strict, and all entries after L through K−1 are greater than 7.
- The last floor((K−40)/6) calculations through K satisfy the Q recurrence with legal backward addresses.
- Q(K)=K.

There is also a banded variant with floor((K−240)/36) verified calculations. In that variant all L<j<K satisfy j/8≤Q(j)≤3j/4. The fit to the genuine prefix is only guaranteed through L; the deliberately programmed middle seed is not claimed to satisfy the recurrence.

## Construction: two disjoint address lanes

Let r be the number of verified calculations and s=K−r the seed end. Starting at s−1, prescribe a slowly increasing sequence x_t=B+3(t−s+1) through K−1, followed by the single target x_K=K. For rows n=s+1 through K, the two predecessor addresses are

    a_n=n−x_(n−1),  b_n=n−x_(n−2)=a_n+3.

The a-lane steps down by two, so the two lanes have opposite parity. They never reuse an address, either within a lane or across lanes. Set the seed values at a_n and b_n to floor(x_n/2) and ceil(x_n/2), respectively. Set the two end-of-seed values at s−1 and s, and fill other unprescribed entries above L by ceil(j/2). Induction then verifies every promised recurrence row.

In the base construction B=16 and r=floor((K−40)/6). Then x_(K−1)≤K/2−4. All programmed addresses exceed K/2+3, hence are after L, and their maximum is b_(s+1)=s+1−B≤s−15. They never touch either seed end. Thus every programmed value is strictly below its address, including both halves of K. The prescribed old outputs are all below their row indices and the smallest programmed half is at least 11.

In the banded construction B=ceil(K/4)+16 and r=floor((K−240)/36). Then x_(K−1)≤K/3−3, so all programmed addresses are at least 2K/3+3. The largest programmed half, ceil(K/2), is at most three quarters of even that smallest address. The smallest programmed half is at least K/8, which is at least one eighth of every address. The prescribed old outputs x_t and the unused seed entries also lie in their stated index-wise bands.

For example, keep the first 10,000 genuine values. The simple construction verifies 4,160 consecutive recurrence calculations ending in Q(25,000)=25,000. The banded construction verifies 687 and maintains the gap from saturation through 24,999. Neither is a computation of ordinary Q beyond its unmodified prefix.

The transferable point from [the binomial-mark archive](https://github.com/eliottcassidy2000/math/commit/10d81c00aa7d0f0645889384cdc750561a5848af) is to look for a read that separates the addresses; here parity makes the two address lanes disjoint. A route toward genuine Q must exploit the *consistency of those old lookup values with their own recurrences*, not simply their individual inequalities.

## Replay

```js

function genuine(L){
 const q=new Int32Array(L+1);q[1]=q[2]=1;
 for(let n=3;n<=L;n++){const a=n-q[n-1],b=n-q[n-2];if(a<1||b<1)throw Error("undefined base");q[n]=q[a]+q[b];if(q[n]>=n)throw Error("base not strict");}return q;
}
function witness(L,K,band){
 if(L<14||K<Math.max(2*L+20,300))throw Error("parameters");
 const r=Math.floor(band?(K-240)/36:(K-40)/6), s=K-r, B=band?Math.ceil(K/4)+16:16;
 const q=new Int32Array(K+1), Q=genuine(L), used=new Set();
 q.set(Q);for(let j=L+1;j<=s;j++)q[j]=Math.ceil(j/2);
 const x=t=>B+3*(t-(s-1));
 q[s-1]=x(s-1);q[s]=x(s);
 for(let n=s+1;n<=K;n++){
  const a=n-x(n-1),b=n-x(n-2),v=n===K?K:x(n);
  for(const [i,z] of [[a,Math.floor(v/2)],[b,Math.ceil(v/2)]]){
   if(i<=L||i>=s-1||used.has(i)||z<=7||z>=i)throw Error("illegal programmed address");
   used.add(i);q[i]=z;
  }
 }
 for(let n=s+1;n<=K;n++){
  const a=n-q[n-1],b=n-q[n-2];
  if(a<1||b<1||a>=n||b>=n)throw Error("undefined");
  q[n]=q[a]+q[b];if(q[n]!== (n===K?K:x(n)))throw Error("program");
 }
 for(let n=L+1;n<K;n++){
  if(q[n]<=7||q[n]>=n||band&&(8*q[n]<n||4*q[n]>3*n))throw Error("invariant");
 }
 if(q[K]!==K)throw Error("missed saturation");
 return {base:L,seed:s,verified:r,saturated:K,band,firstAddress:Math.max(...used),lastAddress:Math.min(...used),tail:[...q.slice(K-3)]};
}
const Z=[witness(14,3000,false),witness(10000,25000,true),witness(10000,25000,false)];

console.log(Z);
```
