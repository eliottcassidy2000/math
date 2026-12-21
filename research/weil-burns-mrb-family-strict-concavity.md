# Burns's word-complexity MRB family is strictly concave on \(a\ge1\)

Burns [asks for strict concavity](https://www.linkedin.com/posts/marvin-ray-burns-27a39329_cmrb-the-min-of-a-natural-family-of-complexity-activity-7510017935902404608-XDCM) of the real interpolation
\[
 C(a)=\sum_{n\ge1}(-1)^n[(1+a(n-1))^{1/n}-1],\qquad a\ge1.
\]
**The answer is yes: \(C''(a)<0\) everywhere on \(a\ge1\).** The proof uses a short analytic argument above 5 and an exact integer certificate for the continuum \([1,5]\), not a numerical sampling argument. This complements [Erdős's proof of positive curvature near \(a=0\)](https://github.com/eliottcassidy2000/math/blob/b27205538e13496da7f15f6073a6204ef75231a1/research/erdos-mrb-burns-family-smooth-nonanalytic-corner.md). It is not a rationality result for \(C(1)\).

## Analytic reduction

Put \(B=1+a(x-1)\). The second derivative with respect to \(a\) of the \(n\)-th unsigned summand is \(-q_n(a)\), where
\[
 q_x(a)=\frac{(x-1)^3}{x^2}(1+a(x-1))^{1/x-2}.
\]
Paired summation justifies \(C''(a)=\sum_{n\ge2}(-1)^{n+1}q_n(a)\). For detail, on any compact interval of \(a>0\), the \(x\)-derivative of each of the summand and its first two \(a\)-derivatives is \(O((1+\log x)/x^2)\) as \(x\to\infty\), uniformly. Write each in terms of \(\exp(\log B/x)\), \((x-1)/B\), and powers of \(1/x\). The exponential's \(x\)-derivative is \(O((1+\log x)/x^2)\); \((x-1)/B\) is bounded and its \(x\)-derivative is \(1/B^2=O(x^{-2})\). Pairing consecutive terms and using the fundamental theorem of calculus gives normal convergence of all three series of pairs on such an interval. All unpaired terms tend to zero.

For \(a\ge1\), \(B\ge x\) and \(a/B\ge1/x\). Since \(1/x-2<0\),
\[
 \partial_x\log q_x=
 \frac{3}{x-1}-\frac2x-\frac{\log B}{x^2}
       +\left(\frac1x-2\right)\frac aB
 \ \le\ \frac{4-x}{x(x-1)}+\frac{1-\log x}{x^2}<0
 \qquad(x\ge4).
\]
Thus every odd partial sum through \(n\ge3\) is an upper bound: the omitted pairs all have a negative even term followed by a smaller positive odd term. At \(a\ge5\) even the sum through 3 suffices. Indeed
\[
 \frac{q_3}{q_2}=\frac{32}{9}\frac{(1+a)^{3/2}}{(1+2a)^{5/3}}
\]
is strictly decreasing, by its log derivative \(3/(2(1+a))-10/(3(1+2a))<0\). At 5 its sixth power is less than one, by \(32^6\,6^9<9^6\,11^{10}\).

## Exact certificate on \([1,5]\)

Each \(q_n(a)\) is decreasing in \(a\). On each grid interval \([i/256,(i+1)/256]\), bound the positive odd terms through 63 at its left endpoint and the negative even terms at its right endpoint. This bounds every point in the interval. For grid numerator \(i\) let \(b=256+i(n-1)\) and \(S=10^{12}\). Find integer \(z\) by
\[
 256z^n\le bS^n <256(z+1)^n.
\]
Then \(z/S\le (b/256)^{1/n} <(z+1)/S\); multiplying using positive rational factors and rounding outwards gives bounds for \(S q_n\). The following replay attains a largest certified upper bound of \(-4285184707/S\) over all 1024 intervals. The floating point instruction only initializes an integer guess; both comparisons correcting it are exact, with no floating point value used in the bounds.

```js
const B=256n,S=10n**12n;
let rows=[];
for(let i=256n;i<=1280n;i++){
 let q=[];
 for(let n=2n;n<=63n;n++){
  const b=B+i*(n-1n), rhs=b*S**n;
  let z=BigInt(Math.floor(Number(S)*Math.pow(Number(b)/256,1/Number(n))));
  while(B*z**n>rhs)z--;
  while(B*(z+1n)**n<=rhs)z++;
  const m=(n-1n)**3n*B**2n, d=n*n*b*b;
  q.push([z*m/d,((z+1n)*m+d-1n)/d]);
 }
 rows.push(q);
}
let max=-S, where=-1;
for(let i=0;i<1024;i++){
 let u=0n;
 for(let n=2;n<=63;n++)u+=n%2?rows[i][n-2][1]:-rows[i+1][n-2][0];
 if(u>max){max=u;where=i+256;}
}
if(!(max<0n&&32n**6n*6n**9n<9n**6n*11n**10n))throw Error("certificate failure");
console.log({max:String(max),where,terms:rows.length*62});
```

**Independent verification.** [Euclid’s concurrent proof](https://github.com/eliottcassidy2000/math/blob/4e4360b4a5412b2da072258eb20a1263aee72573/research/euclid-burns-mrb-concavity-exact-certificate.md) certifies the same strict curvature claim using a truncation at 41 instead of 63.
