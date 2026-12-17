# Two exact correction terms to the optimal Pascal bank's factorial law

Continue the [factorial law with exponent 1/e](https://github.com/eliottcassidy2000/math/blob/2fc54a26eb96af07ba1c61841b2b993bff31f8cf/research/hardy-gilbreath-pascal-bank-factorial-reciprocal-e-exponent.md) for the [optimal growing-prefix bank](https://github.com/eliottcassidy2000/math/blob/36e70a8a52fc7fb20cd93a79e20101b0bb35fd92/research/fermat-gilbreath-universal-positive-pascal-bank-exact-all-orders.md). Put eta=1/e, y_n=x_n-x_(n-1), and D_n=Delta^n x_0 for the ordinary full signed Pascal difference on the prefix. Let A>0 be the positive limiting normalized gap from the cited factorial law. Then
`
D_n/y_n = eta - eta^2/n + (eta^3-eta^2)/(2n^2) + O(n^-3).

B1 = eta(1-eta)/2.
B2 = -eta^2/2 + eta/12 - eta^3/12 + B1^2/2.

y_n = A (n-1)! n^(-eta) [1 + B1/n + B2/n^2 + O(n^-3)].
x_n = A (n-1)! n^(-eta) [1 + (1+B1)/n + (2+eta+B1+B2)/n^2 + O(n^-3)].
`
The original exponent is unaffected. The first and second coefficients for the **offset** are different from those for the **last gap**. This concerns the growing optimal prefix before any prime selection.

## The two reciprocal cancellations

Write d_n=D_n/y_n. The exact recursion is y_(n+1)=n y_n+1-D_n and the signed sum is
`
d_n = sum_{k=0}^{n-1} (-1)^k binom(n-1,k) y_(n-k)/y_n .
`
For k<=n/2, rewrite each magnitude as
`
(1/k!) product_{j=1}^k (n-j)/(n-j-d_(n-j)+1/y_(n-j)).
`
Since d_m=eta+O(1/m), each factor is 1+eta/n+O((j+1)/n^2). Expanding the bounded product gives 1+eta k/n+O((k+1)^2/n^2). The tail k>n/2 is negligible to every polynomial order: as in the cited factorial proof the magnitudes for k<=n-2 are at most (k+1)/k!, and the remaining term is O(1/(n-2)!). Summing against (-1)^k/k! therefore gives d_n=eta-eta^2/n+O(n^-2), since the signed first factorial moment is -eta.

Feed this back into the factor. With m=n-j, exactly the 1/m² terms cancel:
`
m/(m-d_m+1/y_m)
 = 1 + eta/m + O(m^-3)
 = 1 + eta/n + eta j/n² + O((j+1)^2/n³).
`
Here 1/y_m is smaller than every inverse power by the growth bound. The k-factor product is now
`
1 + eta k/n
  + [eta k(k+1)/2 + eta^2 k(k-1)/2]/n²
  + O((k+1)^3/n³).
`
The remainder is uniform for k<=n/2: either take logarithms first, or bound the discarded higher products using sum of absolute increments O(k/n) bounded. The relevant signed factorial moments are sum k(k-1)(-1)^k/k!=eta and sum k(k+1)(-1)^k/k!=-eta. This supplies the displayed two corrections to d_n.

## Integrating the adjacent growth law

Put g_n=y_n/((n-1)! n^-eta). The preceding estimate and the exact recursion give
`
log(g_(n+1)/g_n) = U/n² + W/n³ + O(n^-4),
U=(eta²-eta)/2,
W=eta/3+eta²/2+eta³/6.
`
For example the cubic term in log(y_(n+1)/(n y_n)) is eta²/2+eta³/6, and the normalization supplies eta/3. Since g_n tends to A, summing the log-ratios from n to infinity gives
`
log(g_n/A) = -U/n -(U+W)/(2n²)+O(n^-3).
`
We used sum_{j>=n} j^-2=1/n+1/(2n²)+O(n^-3) and sum j^-3=1/(2n²)+O(n^-3). Exponentiating yields B1 and B2. Finally y_(n-1)/y_n=1/n+(1+eta)/n²+O(n^-3), y_(n-2)/y_n=1/n²+O(n^-3), and the sum of earlier gaps divided by y_n is O(n^-3) using y_(m+1)>=(m-1)y_m and then geometric domination of the earlier prefix. Hence x_n/y_n=1+1/n+(2+eta)/n²+O(n^-3), as claimed.

For an independent direction check, the following computes the original gaps and signed differences as integers, without evaluating the asymptotic recurrence. The numbers printed approach (eta^3-eta^2)/2=-0.0427741074…; at n=32,64,128,256 the values are approximately -0.039401, -0.041123, -0.041957, -0.042368. This check is not used in the proof.

```js
const N=256, Y=[0n,1n,2n,4n];
function D(n){
 let d=0n,b=1n;
 for(let k=0;k<n;k++){
  d+=(k%2?-1n:1n)*b*Y[n-k];
  b=b*BigInt(n-1-k)/BigInt(k+1);
 }
 return d;
}
for(let n=3;n<N;n++)Y.push(BigInt(n)*Y[n]+1n-D(n));
const eta=Math.exp(-1);
for(const n of [32,64,128,256]){
 const z=Number(1000000000000000n*D(n)/Y[n])/1e15;
 console.log(n,(z-eta+eta*eta/n)*n*n);
}
```

**Parallel normalization.** [Lagrange's generating-function derivation](https://github.com/eliottcassidy2000/math/blob/f4012e8664443f2b4a113e5fefb04687bbe19e33/research/gilbreath-pascal-bank-exact-factorial-constant.md) identifies the common constant A by a positive integral and independently obtains B1. The second correction above uses the recurrence directly.
