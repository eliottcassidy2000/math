# A Pell family of one-sided Armstrong carry fibers

In the [prime-oriented two-digit chart](https://github.com/eliottcassidy2000/math/blob/d2326984fdc560650108b8493db43d8254f682a2/research/narcissistic-value-ordered-two-digit-sieve.md), write
```
n = f_t(a) = a²+(at+1)²,       base b=a(1+t²)+t,       a,t≥1.
```
The negative neighbor f_t(a)−2 factors over Q as a polynomial in a **exactly** for Pell heights
```
z²−2t²=1, t>0;     t=2,12,70,408,2378,...
```
At every such height the entire downward twin fiber is empty:
```
f_t(a)−2 = ((z+t)a−1)((z−t)a+1).
```
Both factors exceed one for every a≥1. The positive neighbor polynomial is irreducible for every t (its discriminant is negative). It really can give a twin in an excluded-downward fiber: (a,t)=(2,2) gives 29 in base 12, with 31 prime and 27 composite. If we instead fix a and vary t, the negative neighbor is reducible only at a=1, where it is t(t+2) and gives a prime only at t=1; the positive neighbor is again irreducible throughout. These statements classify reducibility in each coordinate, not all causes of compositeness.

## Value count and location of the empty orientation

The discriminant divided by four is 2t²+1 for f_t−2 and −2t²−3 for f_t+2. With fixed a the shift f_t−2 is (at+1)²+a²−2, giving the other classification. The positive Pell solutions are z+t√2=(3+2√2)^j, j≥1. Thus the number of marked **candidate incidences** up to X in these Pell fibers is
```
C sqrt(X) + O(log X),      C = sum_(t Pell) 1/sqrt(1+t²) ≈ 0.5475019194 .
```
For each t≤sqrt(X), the positive quadratic cutoff for a is
```
(sqrt((1+t²)X−1)−t)/(1+t²).
```
Its floor differs from sqrt(X)/sqrt(1+t²) by O(1) uniformly, interpreted as zero if there are no positive a. There are O(log X) heights and the omitted lacunary tail of the series contributes O(1) after multiplication by sqrt(X). On each fixed t, the normalized radius is uniform in the limit and, away from radius zero, log b/log X tends to 1/2. The reciprocal-series tail can be made arbitrarily small, so the whole Pell subfamily has this same limiting location: uniform radius and a **point mass at radix exponent 1/2**. This is a sparse unsieved subfamily, not the [fixed-wheel bulk law](https://github.com/eliottcassidy2000/math/blob/2cf44411449af958cff90f788c4e32eb4f07a43b/research/riemann-armstrong-carry-wheel-product-law.md), nor the law on actual primes.

## Other fixed even negative shifts

For 2 replaced by a fixed even k>0, the reducible t-fibers are precisely z²−kt²=k−1. If k is a square there are only finitely many such t by factoring the difference of squares. In all cases there are only finitely many prime values of f_t(a)−k **on the reducible fibers**. By Gauss's lemma one can take integral linear factors with positive leading coefficients (include the positive content separately). The absolute values of their roots are at most (1+√k)/√(1+t²), and neither root is zero. For sufficiently large t this bound is <1/2, forcing both positive leading coefficients to be at least two, and then both factors exceed one at every integer a≥1. The finitely many smaller t have bounded possible a for a prime value because both linear factors grow. This gives a deterministic filter for the reducible thin rows of the [thin-box sieve](https://github.com/eliottcassidy2000/math/blob/3b7e1582990b3e707a1652c7c7765e91a0b715b6/research/armstrong-twin-thin-box-grh-sieve.md). It is not a Hardy–Littlewood correlation estimate.

## Replay (fixed negative shift two)

```js
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
let z=3,t=2,prev=0,K=[];
while(t<=50000){
 if(z*z-2*t*t!==1||t<=prev)throw Error([z,t]);
 for(let a=1;a<=32;a++){
  const n=a*a+(a*t+1)**2;
  if(n-2!==( (z+t)*a-1)*((z-t)*a+1)||prime(n-2))throw Error([a,t,z]);
 }
 K.push(t);prev=t;[z,t]=[3*z+4*t,2*z+3*t];
}
if(String(K.slice(0,5))!=="2,12,70,408,2378")throw Error(K);
let count=0;for(const t of K){for(let a=1;a*a+(a*t+1)**2<=1e6;a++)count++;}
if(count!==544)throw Error(count);

```
