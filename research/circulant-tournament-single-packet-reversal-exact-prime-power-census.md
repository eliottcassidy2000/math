# A single cyclic Fourier packet has an exact sign-preserving reversal test

The [simplex metric fiber theorem](https://github.com/eliottcassidy2000/math/blob/4d4698222610e6ce35fce7481c81f806a3ac7833/research/circulant-tournament-simplex-metric-rigidity-prime-and-prime-square.md) identifies a separate sign per cyclotomic frequency packet. Beyond prime squares the natural question is whether the unit arc magnitudes survive a specified flip. At every odd prime power there is an exact test and count for **one** packet, including interior packets which do not require all the corresponding cosets to be constant.

Let n=p^e with p odd. Take an odd sign function a on Z/n, zero at 0 and unit elsewhere. Let E_k average in each coset modulo p^k (E₀ is the global average). The packet of frequencies of order p^k is E_k−E_{k−1}. To reverse just that packet, replace a by b=a−2(E_k−E_{k−1})a. This preserves the entire labelled simplex metric by the Fourier-square rule. Put L=p^(e−k).

**Criterion.** In each nonzero coset modulo p^(k−1), the p child cosets modulo p^k must all have the **same sum**, not necessarily the same sign word. In the zero coarse coset, every nonzero child coset must be **constant** in sign; the zero child is unrestricted apart from oddness. The flip changes the signs just in the nonzero children of the zero coarse coset.

**Proof.** On a child, the change is subtraction of twice the same number δ (child average minus coarse average). If δ≠0 and all new entries remain signs, a nonzero child must be monochromatic with old sign δ∈{±1}: to shift both +1 and −1 to signs by a nonzero common amount is impossible. Its child average is then δ, so its coarse average must be zero. A nonzero coarse coset has an odd number pL of signs, and cannot average to zero. Thus no changes occur there and the child sums must match. The centered coarse coset has mean zero by oddness, as does its zero child. In each of the remaining children the length L is odd, making its mean nonzero, so it must be constant for its flip to preserve signs. The conditions conversely give exactly the stated changes.

## Exact count and a mixed-coset example

The number of labelled sign charts admitting this flip is
```
2^((L+p−2)/2) · (Σ_{t=0}^L binom(L,t)^p)^((p^(k−1)−1)/2).
```
Pair the nonzero coarse cosets by negation. In one coset of each pair, choose a common plus count t and choose t of L positions independently in each of its p children. In the centered coarse coset, choose signs for the (p−1)/2 pairs of nonzero children; then choose the (L−1)/2 sign bits in its odd zero child. Every such flip is nontrivial, from the centered nonzero children. For p=3,e=3,k=2 the count is 224, allowing for instance a common sum of −1 in all three children of a noncentral coarse coset with the plus sign at a different site of each. This is not a monochromatic quotient block, even though an entire frequency packet can be turned over without changing the metric.

For k=1 the formula recovers the coset-constant quotient rule. For arbitrary *simultaneous* flips the net isometry can behave differently; this result does not claim those are exactly the independent compositions of individually legal flips. It also concerns labelled cyclic charts, not physical Mondrian layouts or arbitrary tournament isomorphism classes.

## Replay
```js
const choose=(n,k)=>{let r=1;for(let i=1;i<=k;i++)r=r*(n-i+1)/i;return r;};
for(const [p,e] of [[3,1],[3,2],[3,3],[5,2]]){
 const n=p**e,m=(n-1)/2;
 for(let k=1;k<=e;k++){
  const u=p**(k-1),v=p*u,L=n/v;
  let total=0;
  for(let q=0;q<2**m;q++){
   const a=Array(n).fill(0),A=Array(u).fill(0),B=Array(v).fill(0);
   for(let j=1;j<=m;j++){a[j]=q>>(j-1)&1?1:-1;a[n-j]=-a[j];}
   a.forEach((z,i)=>{A[i%u]+=z;B[i%v]+=z;});
   if(a.every((z,i)=>Math.abs(z*p*L-2*(p*B[i%v]-A[i%u]))===(i?p*L:0)))total++;
  }
  const base=Array.from({length:L+1},(_,t)=>choose(L,t)**p).reduce((a,b)=>a+b);
  if(total!==2**((L+p-2)/2)*base**((u-1)/2))throw Error([p,e,k,total]);
 }
}
```
