# Column-normalized wild jets have one marked logarithmic lattice

The [complete local Smith formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/16d993c72526218748ad9afc370979c5c8a57670/sources/project03-single-wild-jet-complete-smith-via-weighted-p-ordering.md) concerns the **unscaled** split bank. There is an exact marked statement after dividing every grade-j column by d^j. Work in a common truncated coordinate T over a mixed-characteristic discrete valuation ring R with ρ=v_R(p). In K[T]/T^(N+1) put
```
Z_d=((1+T)^d−1)/d,    L=log(1+T).
```
For every nonzero d in Z_p with v_p(d)≥1, the R-span of 1,Z_d,…,Z_d^N is **exactly the R-span of 1,L,…,L^N**, in the same marked T coordinates. For a p-adic unit d the normalized span is the ordinary R[T]/T^(N+1).

Let A be the ordinary span and B the common normalized wild span. The least uniformizer powers for the two inclusions are
```
π^u B ⊆ A:  u=ρ floor(N/p),
π^v A ⊆ B:  v=ρ v_p(N!).
```
Thus after column normalization there is no residual dependence on the wild stride, but the tame/wild comparison is still genuinely asymmetric. This does not identify the original unnormalized columns or give a cross-prime gluing.

## The exact integral substitution

Write Z_d=(exp(dL)−1)/d. As a formal series in L it has coefficient d^(i−1)/i! in degree i. This is p-integral for wild d by v_p(i!)≤i−1. Its compositional inverse is log(1+dZ_d)/d, with coefficients ±d^(i−1)/i, also p-integral. Both linear coefficients are 1, so they give inverse integral basis changes on the full truncated spans, not just equal determinants. If d is a unit, binom(d,i)/d is p-integral and the linear term in T is T, so the same invertible-integral argument compares Z_d with T instead. For the unnormalized bank, its Smith profile depends only on v_p(d): write d=p^s·u and substitute T↦(1+T)^u−1, an integral marked coordinate change with integral inverse. That last fact does not cancel the named grade factors d^j.

## Keep the marked denominator in both directions

In a coefficient of L^j, each product contributing to degree n consists of factors 1/i with positive indices summing to n. For every i≥1, v_p(i)≤i/p: if v_p(i)=k≥1, then i≥p^k≥pk, and the case k=0 is immediate. Hence all these products cost at most floor(N/p) p-digits. For sharpness use j=floor(N/p) and read coefficient n=pj of L^j. The product with all indices p has valuation −j, and it is the only product at that valuation. Indeed equality in the ratio bound forces every index to be p (for p=2 it can also be 4, but then the fixed average p would be impossible unless all are 2). Thus there is no cancellation at the leading denominator.

In the reverse direction T=e^L−1. The coefficient in degree n of T^j in L coordinates has denominator dividing n!, since its terms are products of inverse factorials and the multinomial coefficient is integral. At j=1,n=N the coefficient is 1/N!, attaining the bound. The N=0 case has both costs zero. For example p=2,N=16 gives costs 8 and 15 p-digits in the two directions; this is the marked comparison after normalization, not the original stride-dependent Smith list.

## Exact integer replay

Use the signed first-kind and ordinary second-kind Stirling recurrences for the coefficients of the log and exp powers. The following checks both maxima without computing any rational coefficients.
```js
const M=35, C=Array.from({length:M+1},()=>Array(M+1).fill(0n)),
  S=Array.from({length:M+1},()=>Array(M+1).fill(0n)), fact=[1n];
C[0][0]=S[0][0]=1n;
for(let n=1;n<=M;n++){
 fact.push(fact.at(-1)*BigInt(n));
 for(let j=1;j<=n;j++){
   C[n][j]=C[n-1][j-1]-BigInt(n-1)*C[n-1][j];
   S[n][j]=S[n-1][j-1]+BigInt(j)*S[n-1][j];
 }
}
function vp(n,p){
 if(n===0n)return Infinity;
 let v=0;while(n%p===0n){v++;n/=p;}return v;
}
for(const p of [2n,3n,5n,7n])for(let N=1;N<=M;N++){
 let u=0,v=0;
 for(let n=1;n<=N;n++)for(let j=1;j<=n;j++){
   u=Math.max(u,vp(fact[n],p)-vp(fact[j]*C[n][j],p));
   v=Math.max(v,vp(fact[n],p)-vp(fact[j]*S[n][j],p));
 }
 if(u!==Math.floor(N/Number(p))||v!==vp(fact[N],p))
    throw Error([String(p),N,u,v]);
}
```
The logarithm here is a one-prime formal coordinate in the marked truncation. It does not construct an absolute Frobenius transport.
