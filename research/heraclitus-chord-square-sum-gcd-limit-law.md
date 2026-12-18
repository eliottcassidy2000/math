# Gcds in the chorded square-sum wedge: all prime digits and the exact limiting law

Use the [chord-cap counting model](https://github.com/eliottcassidy2000/math/blob/127db08eebb8f35ea43b02ed39850b813028b037/research/first-25-chord-cap-square-sum-signed-collatz-density.md): x>y>0, x²+y²≤R², x+y=k², and in the cap additionally Sx+(R−S)y≥SR for S=floor(R/√2). Write A(R) for the total count in either the cap or the full octant, and C for that domain's positive slice integral, so A(R)∼C R^(3/2). The known primitive proportion 1/ζ(2) is the first entry of an entire law. The cap and full octant have **the same limiting gcd distribution**, though different slice integrals and different finite samples.

For a fixed positive d let L(d) be the least positive integer whose square is divisible by d, so L(d)=∏p^ceil(v_p(d)/2). The exact event d|gcd(x,y) means simultaneously d|y and L(d)|k. Those constraints act on two separately marked directions in the slice chart. The density is
```
P(d divides gcd) = 1/(d L(d)).
```
In particular P(v_p(gcd)≥e)=p^(−e−ceil(e/2)), independently over any finite set of primes. The full mass at g, writing g=b h² with b squarefree, is
```
P(gcd=g) = (1/ζ(2)) · (1/(g L(g))) · ∏_(p|b) p/(p+1).
```
For example the mass at 2 is 1/(6ζ(2)), while the mass at 4 is 1/(8ζ(2)); conditioning on a prime-power transition needs its valuation parity. Every actual signed odd Collatz mark still lies in the unit gcd stratum because 2^a y=3x±1 forces a common divisor to divide 1.

## Proof with uniform absolute error

Write W(t) for the normalized slice width from the pinned chord analysis, so the real y interval at k has length R W(k/√R)+O(1) uniformly; the floor in S accounts for bounded displacement. Counting multiples of d adds only O(1) per slice. If L=L(d)≤c√R for an absolute c, the [same trapezoid estimate](https://github.com/eliottcassidy2000/math/blob/127db08eebb8f35ea43b02ed39850b813028b037/research/first-25-chord-cap-square-sum-signed-collatz-density.md#1-curry-by-the-sum-k) at mesh L/√R gives
```
A_d(R)= C R^(3/2)/(d L) + O( R^(3/4) sqrt(L)/d + sqrt(R)/L + 1 ).
```
The constants here are independent of d. There are no slices if L exceeds c√R, taking c≥2^(1/4). Write d=b h², L=bh, b squarefree. Over L≤X, ∑sqrt(L)/d = O(√X) by summing b^(−1/2)h^(−3/2), ∑1/L = O(log²(2X)), and the number of terms is O(X log(2X)). For the main-term tail ∑_(L>X)(d L)^−1=O(1/X) by summing b^(−2) h^(−3) with bh>X. At X=c√R these estimates make the sum of the absolute errors and the tail O(R). Möbius inversion through multiples of g therefore gives the displayed gcd law with **absolute O(R) error in counts**, uniformly in each individual g.

For clarity, the mass at an exact prime valuation e is p^(−e−ceil(e/2)) minus the same tail at e+1. If e is even this difference is the first tail times (1−p^−2), while if e is odd it is times (1−p^−1); taking products gives the formula. The masses sum to one: for all but finitely many primes the local exponent is zero almost surely because ∑p p^−2 converges, or one may multiply the convergent Euler factors from the probability mass formula. Pointwise convergence of the integer gcd probabilities to masses summing to one also gives convergence in total variation. No pointwise circular discrepancy estimate or square-sum Hamiltonicity is inferred.

At R=144 the cap gcd counts are 24 at 1, five at 2, four at 4, and one each at 7,13,28. At 1440 the first five counts are 604,92,47,57,19, among 977 edges. The sole signed cap mark reported in the source has gcd one. A direct slice replay is:

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(const R of [144,1440]){
 let S=Math.floor(R/Math.SQRT2);
 while(2*(S+1)**2<=R*R)S++;
 while(2*S*S>R*R)S--;
 const A=new Map();
 for(let k=2;k**4<=2*R*R;k++)for(let y=1;2*y<k*k;y++){
  const x=k*k-y;
  if(x*x+y*y>R*R||S*x+(R-S)*y<S*R)continue;
  const g=gcd(x,y);A.set(g,(A.get(g)??0)+1);
 }
 const want=R===144?[24,5,0,4,0,36]:[604,92,47,57,19,977];
 if([1,2,3,4,5].map(g=>A.get(g)??0).concat([...A.values()].reduce((a,b)=>a+b,0)).join()!==want.join())throw Error(R);
}
```
