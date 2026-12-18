# High-order reset histogram collisions grow slower than 3^r

The [sharp small-order collision problem](https://github.com/eliottcassidy2000/math/blob/76782a14f9f531205d0f14ca0905ce839d2513ab/research/gilbreath-dyadic-reset-histograms-arbitrary-support.md) asks for equal-size histograms with matching reset coefficients. Let M_r be the least common mass of two different finite histograms supported on one dyadic progression, matching the leading coefficient and the next r−1 inverse-log coefficients. Then
```
2^r ≤ M_r ≤ O(√r · 2.41^r).
```
This concerns formal histograms, not realizations by a legal Gilbreath tape.

For signed count polynomial P(X)=Σ c_j X^j, equal size is P(1)=0. Equality of the first r coefficient reads is equivalent to Σ c_j 2^(−j) j^a=0 for 0≤a<r: each new coefficient is a nonzero multiple of the next log moment plus earlier ones, and a common dilation changes those moments triangularly. In polynomial language this is the r-fold root at 1/2, using successive applications of X d/dX. By the primitive polynomial divisibility lemma, (1−2X)^r divides P in Z[X]. Thus the nonzero leading coefficient has magnitude at least 2^r and one side has at least that many entries.

The elementary choice (1−X)(1−2X)^r has mass 3^r. To improve the exponential base, write r=5b+s, 0≤s<5, and take
```
B(X)=(1−2X)^5(1+X)(1+X+X²),
P(X)=(1−X) B(X)^b (1−2X)^s.
```
The two cyclotomic factors do not alter the required roots. They change the locations of peaks on the unit circle. For x=cos θ,
```
|B(e^(iθ))|²=(5−4x)^5 (2+2x) (1+2x)^2.
```
This is at most 2.41^10 on [−1,1]. Below is a rational certificate: on each step of length 1/10000 bound the first factor by its left value, the second by its right value, and the squared absolute factor by the larger endpoint value. Exact integer comparison checks every interval. Parseval and Cauchy–Schwarz now give half the coefficient ℓ¹ norm at most
`√(8b+s+2) · 3^s · 2.41^(5b)`.
The degree is at most 8b+s+1, so the construction only uses exponents linear in the number of matched coefficients. The base 2.41 is an upper bound, not claimed optimal.

## Exact replay (Node.js)

```js
const s=10000n,abs=x=>x<0n?-x:x;
for(let a=-s;a<s;a++){
 const b=a+1n,c=abs(2n*a+s),d=abs(2n*b+s);
 const upper=(5n*s-4n*a)**5n*(2n*s+2n*b)*(c>d?c:d)**2n;
 if(upper*100n**10n>241n**10n*s**8n)throw Error("spectral envelope");
}
const mul=(a,b)=>{const c=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));return c;};
const pow=(a,n)=>{let b=[1n];for(let i=0;i<n;i++)b=mul(b,a);return b;};
const root=[1n,-2n], block=mul(pow(root,5),mul([1n,1n],[1n,1n,1n]));
const masses=[];
for(let r=1;r<=30;r++){
 const P=mul([1n,-1n],mul(pow(block,Math.floor(r/5)),pow(root,r%5)));
 if(P.reduce((a,b)=>a+b,0n))throw Error("unequal mass");
 let A=P;
 for(let k=0;k<r;k++){
  const Q=[A[0]];
  for(let j=1;j<A.length-1;j++)Q.push(A[j]+2n*Q[j-1]);
  if(A.at(-1)!==-2n*Q.at(-1))throw Error("root multiplicity");
  A=Q;
 }
 const m=P.filter(c=>c>0n).reduce((a,b)=>a+b,0n);
 if(m<(1n<<BigInt(r)))throw Error("mass lower bound");
 masses.push(String(m));
}
console.log(masses);
```
