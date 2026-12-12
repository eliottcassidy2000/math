# Cyclic averages and 2-adic decorrelation of coherent tournament edits

Use the [coherent all-power profile](https://github.com/eliottcassidy2000/math/commit/dafc18becb29ae10da532d8b2575b8983a8e9899) without converse. Pick a power \(J\) uniformly over one common period, rather than optimizing the cut again at each exponent. Write \(\mathcal L\) for the multiset of cycle lengths above the minimum 2-adic tier, and \(l=2^{a_l}m_l\) with \(m_l\) odd. The averages are
\[
 \mathbb E D(J)=\sum_{l\in\mathcal L}\frac l4,\qquad
 \mathbb E D_{\rm fresh}(J)=
 \sum_{l\in\mathcal L}\frac{a_l}{2}\sum_{d\mid m_l}\frac{\varphi(d)}d .
\]
The covariance of the coherent contributions \(X_l=\operatorname{dist}(J,l\mathbb Z)\) is **zero across distinct 2-adic tiers**. Within one tier, with \(g=\gcd(l,k)\), it is exactly
\[
 \operatorname{Cov}(X_l,X_k)
 =\frac{g^2}{lk}\left(\frac{g^2}{48}+\frac16\right).
\]
Sum this over ordered pairs of lengths in the same tier, including repeats and the diagonal, to obtain the variance of the full coherent profile. The tiers are uncorrelated, not generally independent: for lengths 2 and 4 the parity of the second contribution equals the first.

At \(q=9\) in trace degree three, the only higher lengths are twelve 6-cycles. The coherent average is 18 and its variance is 132. Reoptimizing for each individual power instead makes the average 10. These averages price a cyclic group of Frobenius powers, not arbitrary semilinear maps and not positional clock edits.

## Calculations

For even \(l\), the triangle values over residues modulo \(l\) have mean \(l/4\). In the fresh profile the contribution of that cycle is \(\gcd(J,l)\) if its power still has positive 2-adic length relative to the floor, equivalently \(v_2(J)<a_l\), and otherwise zero. Since \(l\) was already above the original floor, no further floor condition is needed. The 2-primary expectation is \(\sum_{r=0}^{a_l-1}2^r 2^{-r-1}=a_l/2\). The odd term is independent by CRT and has expectation \(m_l^{-1}\sum_{d\mid m_l}d\,\varphi(m_l/d)\). This proves the two means.

For the covariance, first fix \(J\bmod g\). By the generalized CRT its residues modulo \(l\) and \(k\) are then conditionally independent. On a given residue class \(r\bmod g\), if \(s=l/g\) is even, antipodal terms pair to \(l/2\), so the conditional mean is constant \(l/4\). If \(s\) is odd (and \(g\) even), the \(s\) terms are evenly spaced by \(g\). For \(0<r<g/2\) just one more term is on the increasing than on the decreasing side of the triangle, giving slope \(1/s\) for their average. Reflection of the residue class gives the opposite slope on the other half. The average over \(r\) then fixes the additive constant:
\[
  \mathbb E[X_l\mid J\equiv r\bmod g]=\frac l4+\frac gl\left(\operatorname{dist}(r,g\mathbb Z)-\frac g4\right).
\]
With unequal 2-adic valuations at least one conditional mean is constant. With equal valuations both use the displayed form, and \(g\) is even. Summing squares of the triangle values modulo \(g\) gives variance \(g^2/48+1/6\), which proves the covariance.

The pointwise coherent cost is never below the fresh one, and the means are equal only if every higher length is 2 or 4. If a higher length \(l\) has a nontrivial odd part, a power divisible by its entire 2-part, but not by \(l\), creates a strict gap on that term. If it is instead a pure power of 2 at least 8, exponent 3 creates a strict gap there. The lengths 2 and 4 have equality on all exponents by the explicit profile.

## Exact replay

32 divisor-mean and 528 covariance checks using sums of integer cyclic profiles.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a, d=(j,l)=>Math.min(j%l,l-j%l);
const v2=n=>{let s=0;while(!(n%2)){n/=2;s++;}return s};
const phi=n=>Array.from({length:n},(_,x)=>x).filter(x=>gcd(x,n)===1).length;
let nMean=0,nCov=0;
for(let l=2;l<=64;l+=2){
 const a=v2(l),m=l/2**a;
 const sum=Array.from({length:l},(_,j)=>j%2**a?gcd(l,j):0).reduce((s,z)=>s+z,0);
 const den=2*m, num=a*Array.from({length:m},(_,j)=>j+1).filter(r=>m%r===0).reduce((s,r)=>s+(m/r)*phi(r),0);
 if(sum*den!==num*l)throw Error("fresh");
 nMean++;
 for(let k=2;k<=l;k+=2){
  const g=gcd(k,l),P=k*l/g;
  let sum=0;
  for(let j=0;j<P;j++)sum+=(4*d(j,l)-l)*(4*d(j,k)-k);
  const want=v2(k)===a?P*g*g*(g*g+8):0;
  if(sum*3*l*k!==want)throw Error([l,k,sum,want]);
  nCov++;
 }
}
console.log({nMean,nCov});
```
