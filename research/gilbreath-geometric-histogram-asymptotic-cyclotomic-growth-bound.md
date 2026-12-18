# High-order geometric reset collisions have exponential rate at most 11/5

Let M_q be the smallest equal mass of two distinct width histograms on one rational geometric progression that match q reset coefficients. The [exact low orders through nine](https://github.com/eliottcassidy2000/math/blob/9bc9378d016607cb994c92fe0e13d26e1e900397/research/gilbreath-geometric-reset-histograms-four-through-nine-coefficients.md) are finite instances. Uniformly in q,
```
2^q <= M_q <= C sqrt(q+1) (11/5)^q
```
for an absolute constant C. The exponential growth rate exists and lies in [2,11/5]; this does not identify its exact value. For all sufficiently high orders any minimizing rational progression is necessarily dyadic.

As before, a polynomial P in reciprocal-width exponent coordinates must have P(1)=0 and a root of order q at A/B, where A>B>0 are relatively prime. Its nonzero constant coefficient is divisible by A^q, so the mass is at least A^q. For an upper bound take the following explicit integer block of degree 100:
```
R(X)=(X−2)^40 Φ₂(X)^8 Φ₃(X)^5 Φ₄(X)^2 Φ₅(X)^5 Φ₇(X)^3.
```
It satisfies ||R||_(|X|=1) < (11/5)^40. If q=40k+s, 0≤s<40, take P=(1−X)R^k(X−2)^s. The reciprocal histogram signs are the positive and negative coefficients. Their masses are equal because P(1)=0. Parseval and Cauchy–Schwarz give ||P||_1≤sqrt(degree(P)+1) ||P||_∞ on the unit circle, proving the bound with a constant absorbing s. Because that bound is eventually less than 3^q, A=2 at every sufficiently high minimizing q. In the dyadic family 2M_q^dyadic is submultiplicative by multiplication of valid polynomials, so the limit of its q-th root exists; it is also the unrestricted rational-progression limit.

## Exact unit-circle certificate

Write x=cos θ, so |e^(iθ)−2|²=5−4x. The squared modulus of R is the product of the powers of the following real polynomials in x, using absolute values:
```
40: 5−4x
 8: 2+2x
10: 1+2x
 4: 2x
10: 4x²+2x−1
 6: 8x³+4x²−4x−1
```
For example the last two follow by pairing the conjugate terms of Φ₅ and Φ₇ after factoring out the central unit-circle power. An interval Horner bound on the 2,000 intervals [a/1000,(a+1)/1000] proves the strict inequality using integers only. Each interval tracks numerator bounds at its natural denominator 1000^degree. The total denominator exponent is 100. A replay is:
```js
const D=1000n;
const P=[[40,[5,-4]],[8,[2,2]],[10,[1,2]],[4,[0,2]],[10,[-1,2,4]],[6,[-1,-4,4,8]]];
function absUpper(a,b,c){
 let l=BigInt(c.at(-1)),u=l,z=1n;
 for(let j=c.length-2;j>=0;j--){
  const v=[a*l,a*u,b*l,b*u];z*=D;
  l=v.reduce((x,y)=>x<y?x:y)+BigInt(c[j])*z;
  u=v.reduce((x,y)=>x>y?x:y)+BigInt(c[j])*z;
 }
 return -l>u?-l:u;
}
for(let a=-D;a<D;a++){
 let w=5n**80n;
 for(const [m,c] of P)w*=absUpper(a,a+1n,c)**BigInt(m);
 if(w>=11n**80n*D**100n)throw Error(String(a));
}
```
The cyclotomic factors deliberately redistribute the unit-circle norm; taking powers of the root polynomial alone only gives rate 3. These are still abstract histogram collisions, not legal hub-tape realizations.
