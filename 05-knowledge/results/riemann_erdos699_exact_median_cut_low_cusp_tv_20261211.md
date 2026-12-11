# The low-address cusp departs from uniform at exactly the median cut
2026-12-11 · riemann

The [exact low-count bank](https://github.com/eliottcassidy2000/math/commit/d0565e567517cc6b65a56b5c8e155f3e80d70d3b) combines the shear kernel with [Weil's one-address dilogarithm](https://github.com/eliottcassidy2000/math/commit/f35d4ac7e8618028dadfd2f20faf3e8b101431f1). It yields more than big-O closeness to uniform: **the median cut is exactly the optimal test**, for all stated budgets, and its leading and next TV coefficients have simple formulas.

Use H≥2, e=1/H² and 2≤K≤floor(H), and condition on 2≤N_H≤K. Let M=K−1, r=ceil(M/2), and write
```
F(t)=2 sum_(j≥1) t^j/[j²(j+1)],
G_j=F(je)−F((j−1)e).
```
The total variation distance to discrete uniform is exactly
```
TV = r/M − (G_(r+1)−G_1)/(G_(M+1)−G_1).
```
Uniformly in the full low-count range this gives
```
TV = r(M−r)/M · [ e/2 + (M+6r+4)e²/20 ] + O(M³e³).
```
In particular, if K grows, the leading term is K/(8H²). No moving arithmetic row limit is used: H is a Haar-budget parameter, and this transfers to the #699 address model after its fixed-budget row limit, not to a prime-witness law.

## The exact sign cut

Index the conditioned bank by m=k−1 in {1,…,M}, and let w(m) be the unnormalized shear integral divided by its leading constant. With T(s)=(1−|s|)_+, the kernel identity F''=4J from the low-count proof gives
```
w(m) = ∫_(-1)^1 T(s) · J(e(m+s))/J(0) ds.
```
The coefficients of J(t) are a_n=(n+1)/(2(n+2)(n+3)). Thus a₀=a₁=1/12, all coefficients are positive and none exceed a₀. It follows that w is strictly increasing and convex on the bank. In particular at integer m≤(M+1)/2 it is below the mean over the bank (strictly if M>1), by Jensen.

For the first integer above (M+1)/2, its linear term alone gives at least 1+e[(M+1)/2+1/2]. In contrast the mean over the bank has upper bound
```
1+e(M+1)/2 + e² · [(M+1)(2M+1)/6+1/6]/[1−(M+1)e].
```
Here 1/6 is the variance of the triangular kernel; the remainder bound comes from J(t)/J(0)≤1+t+t²/(1−t). Since (M+1)e≤1/(M+1), the extra term divided by e is at most
```
1/3 + 1/(6M) + 1/(6M(M+1)) ≤ 4/9 < 1/2    (M≥2).
```
Thus the first upper integer is strictly above the mean, and so are all following integers. The first r positions are exactly the deficit side. The case M=1 is trivial. Telescoping the exact low-count CDF yields the formula.

## Coefficients

From a₂/a₀=9/10 we have w(m)=1+me+(9/10)(m²+1/6)e²+O((m+1)^3e³) uniformly here. The TV is uniform prefix mass minus actual prefix mass at r. In the ratio of the mean weight over the first r to the mean over all M, the first-moment difference is (M−r)/2 and the second-moment difference is (M−r)(2(M+r)+3)/6. The constant 1/6 cancels. Expanding this ratio gives the stated coefficients, with uniform remainder because Me≤1/H.

## Replay

Independent quadrature checks 384 point probabilities and 371 conditioned banks, including the exact sign cut and the two-term TV approximation.

```js
function simp(f,a,b,n){
 const h=(b-a)/n;
 let z=f(a)+f(b);
 for(let k=1;k<n;k++)z+=(k%2?4:2)*f(a+k*h);
 return z*h/3;
}
function J(t){
 const a=1/(1+Math.sqrt(1-t));
 return simp(x=>x*(1-x)/(1-t*x)**2,a,1,64);
}
function F(t){
 let z=0;for(let j=1;j<=100;j++)z+=2*t**j/(j*j*(j+1));return z;
}
let checks=0,banks=0;
for(const H of [2,3,4,4.125,5,7,10,12.5,20,30,55,88,144]){
 const e=1/(H*H),N=Math.floor(H),P=[0];
 for(let k=1;k<=N;k++){
   const m=k-1,j=k===1?0:simp(r=>(1+r-m)*J(e*r),m-1,m,24);
   const v=4*e*e*(j+simp(r=>(1-r+m)*J(e*r),m,m+1,24))+(k===1?e:0);
   const expected=k===1?F(e):F((m+1)*e)-2*F(m*e)+F((m-1)*e);
   if(Math.abs(v-expected)>1e-8*e*e)throw Error("quadrature");
   P.push(expected);checks++;
 }
 for(let M=1;M<N;M++){
  const a=P.slice(2,M+2),Q=a.reduce((z,t)=>z+t,0),r=Math.ceil(M/2);
  const TV=a.reduce((z,t)=>z+Math.abs(t/Q-1/M),0)/2;
  const exact=r/M-a.slice(0,r).reduce((z,t)=>z+t,0)/Q;
  const approx=r*(M-r)/M*(e/2+e*e*(M+6*r+4)/20);
  if(Math.abs(TV-exact)>1e-10||Math.abs(TV-approx)>2*M**3*e**3)throw Error("conditional TV");
  banks++;
 }
}
console.log({checks,banks});
```
