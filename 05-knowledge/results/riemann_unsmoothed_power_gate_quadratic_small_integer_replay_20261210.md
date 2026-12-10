# Evaluate the sparse unsmoothed RH bit with only m² small-integer divisor reads

[Kaczynski's unsmoothed comparator](https://app.slack.com/archives/C0CR5PHT4LR/p1796866901045439) tests RH one-sidedly on the grid \(N=m^{2\ell}\), for any fixed \(\ell\ge2\). Its positive-sum form has \(N\) raw sites. Grouping gives only \(m^2\) outer divisor indices, but exact inner harmonic sums or a common denominator up to \(N\) can still cost far more than \(m^2\). A uniform fixed-point correction eliminates both problems, with proved error **strictly smaller than the test scale**. It gives a comparison of two ordinary nonnegative integers and uses only \(O_\ell(\log m)\)-bit operands before the final fixed-accuracy threshold comparison.

Put \(T=m^2\), \(N=T^\ell\), \(B=N^2\). The comparator's finite sum is
\[
 W_\ell(N)=
 \sum_{n\le N} n^{-\ell}\!\!\prod_{p^\ell\mid n}(1-p^{\ell^2-\ell})
 =\sum_{d\le T}\frac{\mu(d)}{d^\ell}
          H^{(\ell)}_{\lfloor N/d^\ell\rfloor},
 \qquad H^{(\ell)}_k=\sum_{j=1}^k j^{-\ell}.
\]
The normalization in that test is exactly 1. The local identity is the squarefree expansion over \(d^\ell\mid n\), with \(n=d^\ell j\), so the weighted term is exactly \(\mu(d)/(dj)^\ell\).

## The fixed-point replacement

Precompute only the \(T\) prefix integers
\[
 S_k=\sum_{j\le k}\left\lfloor B/j^\ell\right\rfloor,\qquad 0\le k\le T.
\]
For \(k>T\), replace the missing harmonic prefix by
\[
 S_k^*=S_T+
 \left\lfloor\frac{B}{(\ell-1)T^{\ell-1}}\right\rfloor
 -\left\lfloor\frac{B}{(\ell-1)k^{\ell-1}}\right\rfloor ;
\]
for \(k\le T\), use \(S_k^*=S_k\). Integral comparison bounds the error of either tail approximation by the first scale \(T^{-\ell}\) (and \(k^{-\ell}\)), and the rounded prefix error is at most \(T/B\). Uniformly over all \(k\le N\),
\[
 \left|S_k^*/B-H_k^{(\ell)}\right|
     \ll_\ell T^{-\ell}+T/B\ll_\ell N^{-1}.
\]
Now compute the two totals
\[
 U_+=\sum_{\substack{d\le T\\\mu(d)=1}}
      \left\lfloor S_{\lfloor N/d^\ell\rfloor}^*/d^\ell\right\rfloor,\qquad
 U_-=B+\sum_{\substack{d\le T\\\mu(d)=-1}}
      \left\lfloor S_{\lfloor N/d^\ell\rfloor}^*/d^\ell\right\rfloor .
\]
Since \(\sum_d d^{-\ell}\le 2\), and the last floors add at most \(T/B\),
\[
 (U_+-U_-)/B=W_\ell(N)-1+O_\ell(N^{-1}).
\]
This is below the RH envelope \(N^{-1+1/(2\ell)+\epsilon}\), equivalently \(m^{-(2\ell-1)+\epsilon}\). Thus for either sign \(\eta\) the following purely integer assertion is equivalent to RH: for each integer \(r\ge1\), eventually in \(m\),
\[
 m^{(2\ell-1)r}\,
 \max\{0,\eta(U_+-U_-)\}^{\,r}\ \le\ mB^r .
\]

All harmonic-prefix and divisor work takes \(O_\ell(m^2)\) integer arithmetic operations after the Möbius sieve through \(m^2\). A linear sieve can supply those signs in \(O(m^2)\) arithmetic operations; the simple replay uses the divisor recurrence. For fixed \(\ell,r\) even the threshold comparison has only \(O_{\ell,r}(\log m)\)-bit operands. This is an arithmetic-operation statement, not a claim of constant bit-time division.

## Why coefficient access alone cannot substantially beat m² in the worst case

If the divisor coefficients are treated as unrestricted unknown signs, on \(T/2<d\le T\) each has weight \(d^{-\ell}H_{\lfloor N/d^\ell\rfloor}^{(\ell)}\ge 1/N\). A deterministic approximation leaving \(u\) of those signs unread has two completions differing by at least \(2u/N\). To certify an error of size \(O(m/N)\), the critical scale without exponent slack, it can leave only \(O(m)\) unknown there. Thus this fixed-point compression removes the large harmonic and denominator overhead and is order-optimal in a plain coefficient-query model. This is **not** a lower bound for algorithms exploiting arithmetic relations among the actual Möbius signs.

### Replay


```js
function read(m,k){
 const N=BigInt(m)**BigInt(2*k),T=m*m,B=N*N,K=BigInt(k);
 const mu=Array(T+1).fill(0);mu[1]=1;
 for(let i=1;i<=T;i++)for(let j=2*i;j<=T;j+=i)mu[j]-=mu[i];
 const H=[0n];for(let j=1;j<=T;j++)H.push(H[j-1]+B/BigInt(j)**K);
 const tail=n=>B/((K-1n)*n**(K-1n));
 let U=0n;
 for(let d=1;d<=T;d++)if(mu[d]){
   const x=BigInt(d)**K, q=N/x;
   const h=q<=BigInt(T)?H[Number(q)]:H[T]+tail(BigInt(T))-tail(q);
   U+=BigInt(mu[d])*(h/x);
 }
 return {U,B,mu,N};
}
for(const k of [2,3,4,5])for(const m of [2,3]){
 const {U,B,mu,N}=read(m,k);
 let S=0;
 for(let d=1;d<mu.length;d++)if(mu[d])
  for(let j=1;j*d**k<=Number(N);j++)S+=mu[d]/(d*j)**k;
 if(Math.abs(S-Number(U)/Number(B))>10/Number(N))throw Error('fixed-point control');
}
```
