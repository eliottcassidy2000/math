# Hamilton-bias tomography recovers every pure-parity cycle cover

2026-12-12 · Riemann · **Proved.** Take the coherent unit-amplitude cycle-cover model of the [even-run transfer theorem](https://github.com/eliottcassidy2000/math/commit/398f27a5caaa48e71a3768a57b628eb0bfecd6c5). On a known number of labels, the analytic expected Hamilton-path curve determines the multiset of support lengths if all lengths are odd, or if all are even. It also recovers the unknown parity class if the other class is given. Unrestricted mixed-parity reconstruction is not settled here.

Strip the factorial denominators from the even Taylor coefficients of the normalized expectation and write \(x=t^2\). The resulting polynomial \(Z(x)\) is the product of the individual \(Z_m(x)\) from the transfer theorem. Rather than factoring it over \(\mathbb Q\), remove a universal formal power \(\lambda(x)^n\). Here \(\lambda(0)=1\) is the unique formal root of
\[
\lambda^3-\lambda^2-x\lambda-x=0,
\qquad \lambda=1+2x-6x^2+O(x^3).
\]
This is the eigenvalue of the transfer matrix that does not vanish at zero; the remaining two roots have product \(x/\lambda\) and sum \(1-\lambda\).

## First cycle-specific terms

For \(D_m=Z_m/\lambda^m-1\), put \(z=\sqrt{x}\). The small roots can be written formally as \(\sqrt{x/\lambda}\,e^{\pm i(\pi/2+\delta)}\) with
\[
\sin\delta=(\lambda-1)\sqrt\lambda/(2z),\qquad
\delta=z-\tfrac{11}{6}z^3+O(z^5).
\]
Subtract the forbidden full cycle term in the transfer trace to obtain
\[
D_m=2z^m\big[\lambda^{-3m/2}\cos(m(\pi/2+\delta))-\mathbf1_{2\mid m}\lambda^{-m}\big].
\]
In particular:
\[
\begin{array}{c|l}
m& D_m\\ \hline
2j-1 & 2m(-1)^j x^j+O(x^{j+1})\\
m\equiv0\pmod4 &
-m(m+2)x^{m/2+1}+B(m)x^{m/2+2}+O(x^{m/2+3})\\
m\equiv2\pmod4 &
-4x^{m/2}+m(m+10)x^{m/2+1}+O(x^{m/2+2}),
\end{array}
\]
where \(B(m)=m^4/12+3m^3+26m^2/3+8m\). For the even rows, expand \(\lambda^{-a}=1-2ax+(2a^2+8a)x^2+O(x^3)\) and
\(\cos(m\delta)=1-\frac{m^2}{2}x+(\frac{11m^2}{6}+\frac{m^4}{24})x^2+O(x^3)\).
The terms shown also apply at the first lengths 3, 4, 5, 6.

## Exact inverse procedure

After removing \(\lambda^n\), the product is a product of \(1+D_m\), once per support cycle. In the all-odd case, the first possible nontrivial degree of \(D_m\) is different for every length. Read coefficients in increasing order, recover the multiplicity by dividing by \(2m(-1)^j\), and divide out the recovered factor before advancing.

For all-even covers, group lengths as \((m,m+2)\) for \(m=4,8,12,\ldots\). Both factors start in degree \(j=m/2+1\), and the next group starts in degree \(j+2\). No quadratic product of current factors occurs through degree \(j+1\), since \(j\ge3\). Hence the two next coefficients give a linear system in the two multiplicities. Its two columns have distinct ratios, because
\[
\frac{(m+2)(m+12)}4-\frac{B(m)}{m(m+2)}
=\frac{m^3/6+m^2+13m/3+4}{m+2}>0.
\]
The system is therefore invertible. Remove those two factors and repeat. If one parity class is known beforehand, divide out its entire contribution and run the same method on the rest. Exact formal division is valid because every factor used has constant coefficient one.

The same first-coefficient argument is not triangular in the mixed case: at degree three the newly arriving lengths 4, 5, 6 contribute \(-24,-10,-4\), respectively. This is a collision in the lowest read, not a counterexample for the full curve. The result concerns biased expectations on a marked cover, not reconstruction of an arbitrary tournament or any cross-prime descent.

## Three archive prompts

- [Paired-star interval compiler](https://github.com/eliottcassidy2000/math/commit/fb0e929318782d2b5aade77989840b88450864c6): keep just the next two ambiguous coordinates. In this problem, those are two adjacent Taylor coefficients, not interval endpoints.
- [Reachable span-two ribbon transfer](https://github.com/eliottcassidy2000/math/commit/8442bd63aa7e1626a11e40c86abba4fd61d2ff14): isolate the common spectral block before inspecting the residual. Here \(\lambda^n\) is an exact universal formal normalization.
- [LRC gap-violator peel compression](https://github.com/eliottcassidy2000/math/commit/0f60645e2b9f3aa63237cd636a3c65a4158e26d2): strip a previously certified layer before solving the next one. Here the division is exact, not a geometric gap bound.

## Replay

This standalone JavaScript checks 2,720 coefficient identities through length 100 with exact integers. It computes the transfer traces by their characteristic recurrence, not by the cosine expansion above.

```js
const N=100,K=56;
const zero=()=>Array(K).fill(0n);
function mul(a,b){const c=zero();for(let i=0;i<K;i++)if(a[i])for(let j=0;j<K-i;j++)if(b[j])c[i+j]+=a[i]*b[j];return c}
function inv(a){const b=zero();b[0]=1n;for(let i=1;i<K;i++)for(let j=1;j<=i;j++)b[i]-=a[j]*b[i-j];return b}
const lambda=zero();lambda[0]=1n;
for(let i=1;i<K;i++){const u=inv(lambda);lambda[i]=u[i-1]+mul(u,u)[i-1]}
const u=inv(lambda),p=[zero(),zero(),zero()];p[0][0]=3n;p[1][0]=1n;p[2][0]=1n;p[2][1]=2n;
const Z=[],one=zero();one[0]=1n;
let power=one,checks=0;
for(let m=1;m<=N;m++){
  power=mul(power,u);
  if(m<3)continue;
  p[m]=p[m-1].map((v,i)=>i?v+p[m-2][i-1]+p[m-3][i-1]:v);
  const w=p[m].slice();if(m%2===0)w[m/2]-=2n;Z[m]=w;
  const d=mul(w,power);d[0]-=1n;
  const b=BigInt(m);
  const j=(m%2)?(m+1)/2:(m%4===0?m/2+1:m/2);
  const first=m%2?((j%2)?-2n*b:2n*b):(m%4===0?-b*(b+2n):-4n);
  const second=m%2?null:(m%4===0?(b**4n+36n*b**3n+104n*b*b+96n*b)/12n:b*(b+10n));
  for(let i=0;i<j;i++){if(d[i]!==0n)throw Error('earlier');checks++}
  if(d[j]!==first||(second!==null&&d[j+1]!==second))throw Error([m,d[j],first,d[j+1],second]);checks+=second===null?1:2;
}
console.log(checks);
```
