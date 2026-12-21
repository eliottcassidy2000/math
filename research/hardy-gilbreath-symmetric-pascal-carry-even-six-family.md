# The two-for-one Pascal carry works at every width 2 mod 6

[Neményi’s carry construction](https://github.com/eliottcassidy2000/math/blob/437dd21ae0ee5ad23066051eaae66390e000b337/research/nemenyi-gilbreath-symmetric-35-pascal-carry-families.md) yields three spread-out height-two optima at width 7^a+1. The cancellation construction actually works for **every** k≡2 mod 6 with k>=8, with an explicit nonzero penultimate coefficient. It is degree-optimal whenever k−1 is any odd prime power (not just a power of 7).

Take k=3j+2 with j even and j>=2. Start from the symmetric height function with h(0)=0, h(w)=1 for 1<=w<k, and h(k)=2. Its top difference is zero and its penultimate difference is 1. Form two new tables by setting the proper layers j,k−j to zero, and additionally turning off **either** j+1 or k−j−1. All four of these available interior labels are distinct for j>=2.

The top-row identity
```
binom(k,j+1) = 2 binom(k,j)
```
follows immediately from k−j=2(j+1). The two removed j-type weights have positive sign in the even top difference, and either removed adjacent layer has the opposite sign. Thus both new tables cancel the top difference.

Write C=binom(k,j) and B=binom(k−1,j−1)=jC/k. In the penultimate signed row the two removed j-type layers contribute −C in total. The next removed layer contributes 2C(k−j−1)/k if its index is j+1, and 2C(j+1)/k if its index is k−j−1. Therefore the new penultimate differences, in that order, are **1−B and 1+B**. Since B>1, the degree of each is exactly k−1. This shows that the carry trades apparent symmetry for a large, explicitly centered pair of penultimate coefficients.

For degree optimality at k=p^a+1, put q=p^a and assume p odd. If degree were <q, the integer Newton coefficients and (1+X)^q≡1+X^q modulo p would imply h(k)≡h(1) modulo p, impossible since h(k)=2 and h(1) is binary. So every odd prime p≡1 mod 3 with any exponent, and every odd prime p≡2 mod 3 with an even exponent, supplies widths in this family. For example powers 5^(2a) give infinitely many tied optima at widths 26,626,... independent of the 7-family. At non-prime-power widths the construction asserts three degree-(k−1) tables, not that lower degree is impossible.

## Exact check
```js
for(let k=8;k<=302;k+=6){
 const j=(k-2)/3,A=[1n],C=[1n];
 for(let i=1;i<=k;i++)A.push(A[i-1]*BigInt(k-i+1)/BigInt(i));
 for(let i=1;i<k;i++)C.push(C[i-1]*BigInt(k-i)/BigInt(i));
 const B=C[j-1];
 for(const [r,E] of [[j+1,1n-B],[k-j-1,1n+B]]){
  const h=Array(k+1).fill(1n);h[0]=h[j]=h[k-j]=h[r]=0n;h[k]=2n;
  const delta=(N,row)=>row.reduce((s,x,i)=>s+x*h[i]*((N-i)&1?-1n:1n),0n);
  if(delta(k,A)!==0n||delta(k-1,C)!==E||E===0n)throw Error(k);
 }
}
```
