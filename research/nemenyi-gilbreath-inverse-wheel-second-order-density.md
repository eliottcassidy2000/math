# The second-order density of the five-unit Gilbreath wheel

**Proved for full admissibility, not prime adjacency.** In the [inverse compiler's notation](https://github.com/eliottcassidy2000/math/blob/8838a0aee662679ed3659121cbe530c9de5f54ef/research/shannon-gilbreath-inverse-wheel-exact-density-records-ten-trillion.md), let \(D(L)\) be the limiting relative density among prime parameters \(q\equiv1\bmod3\) admitting an all-wheel word of \(L\) raw half-gaps at cap \(q+5\). Set \(c=7/20\). For \(x\in[0,1]\), let \(g(x)\) be the largest normalized circular gap of the four points \(0,-3x,x-1/2,4x\) modulo one. Define the one-phase measure
\[
f(u)=\big|\{x\in[0,1]:g(x)\ge1/(4u)\}\big|,\qquad c<u\le1 .
\]
Then
\[
-\log D(L)=cL+\kappa\frac{L}{\log L}+o(L/\log L),
\qquad
\kappa=-\int_c^1\log f(u)\,du.
\]
Numerical quadrature gives \(\kappa\approx0.34993\); the integral formula, not the decimal rounding, is the exact assertion.

## Why the common template does not change the coefficient

For each wheel \(p\le L+1\) with nonzero cycle advance, allowing **any** template requires a pure-circle spacing of at least \(L-O(1)\), because at most five collar gaps can be added. Conversely, a spacing of \(L+O(1)\), with a sufficiently large absolute additive margin, fits the **same fixed collar-free starting phase** at every such wheel: among the consecutive start indices inside the empty arc, one has its prescribed phase modulo four. This is the named-phase alignment in the finite compiler; no independence between competing templates is asserted. At \(q=-8\bmod p\) the fixed pure phase passes because the cycle repeats a proper residue set, including at 3 and 5. Hence these two local predicates give lower and upper *products* bracketing the true CRT density.

The shifted four-hit formula in the [exact rounding proof](https://github.com/eliottcassidy2000/math/blob/3e02b9d37a16f5a730542013c2e707a9c7c22962/research/nemenyi-gilbreath-five-unit-exact-blocker-rounding.md) changes the normalized gap by \(O(1/p)\). The function \(g\) is piecewise affine with finitely many pieces of nonzero slope (on a fixed order of the four points, each gap uses two different slopes). Its maximum \(5/7\) is reached at the two marked phases \(3/7,4/7\). In particular \(f(u)\) is continuous, Lipschitz on the displayed interval, and comparable to \(u-c\) at its left edge. Each threshold set is a union of a bounded number of intervals. Uniform mesh counting, with the one forbidden inverse \(16j=1\bmod p\) and the one reset phase accounted for separately, therefore estimates **both** bounding local fractions by
\[
f(p/L)+O(1/p)
\]
whenever \(p>cL\). For \(p<cL-O(1)\) only the reset works, so its local factor is exactly \(1/(p-1)\) (apart from the conditioned small wheels). The boundary primes \(p=cL+O(1)\) cost at most \(O(\log L)\) in either product, even if the reset is their only permitted choice. The total reset logarithm is \(\vartheta(cL)+O(\log L+\log\log L)\).

## Evaluating the prime product

Discard the narrow nonreset boundary strip of width \(L/(\log L)^3\). This changes the log product by at most its number of integer positions times \(O(\log L)\), which is \(o(L/\log L)\), since a reset always remains available. Outside it, \(f(p/L)\gg(\log L)^{-3}\), so the summed logarithmic error from the uniform \(O(1/p)\) approximation is \(O((\log L)^3)\) or smaller. On a fixed compact subinterval \([c+\epsilon,1]\), the prime number theorem gives the usual weighted Riemann sum. For the omitted portion closer to \(c\), split into intervals whose distance from \(cL\) is between \(2^{-m-1}\epsilon L\) and \(2^{-m}\epsilon L\). Down to the discarded strip, the classical prime number theorem error \(O(L e^{-b\sqrt{\log L}})\) gives \(O(2^{-m}\epsilon L/\log L)\) primes in each interval. Since \(|\log f|\) there is \(O(1+m+|\log\epsilon|)\), the total scaled omission is \(O(\epsilon(1+|\log\epsilon|))\). Taking \(\epsilon\) to zero proves the integral coefficient. The same prime number theorem replaces \(\vartheta(cL)\) by \(cL+o(L/\log L)\).

A density among parameters still gives no estimate uniform enough in the *least actual parameter* unless extra distribution estimates are supplied. It also does not manufacture primes at marked sites or guarantee there are no intervening primes. The [q=13 adjacency census](https://github.com/eliottcassidy2000/math/blob/73b1ff772826646576d972d75e98382173e60c6f/research/nemenyi-gilbreath-first-blocker-five-actual-billion.md) illustrates that separate issue.

## Numerical integral

Use the same \(1/168\) breakpoint grid as the four-hit rounding proof. On each cell, the complement of “at least one gap reaches the level” is the intersection of the four affine inequalities, hence an interval. Midpoint quadrature after \(u=c+(1-c)t^2\) handles the integrable logarithmic singularity. This is an approximation, not interval-certified rounding.

```js
const mod=x=>x-Math.floor(x);
function phaseMass(level){
 let mass=0;
 for(let j=0;j<168;j++){
  const l=j/168,r=(j+1)/168,m=(l+r)/2;
  const V=[[0,0],[-3,0],[1,-.5],[4,0]].map(([s,b])=>[s,b-Math.floor(s*m+b)]).sort((a,b)=>(a[0]-b[0])*m+a[1]-b[1]);
  let L=l,R=r;
  for(let i=0;i<4;i++){
   const w=V[i],v=V[(i+1)%4],s=v[0]-w[0],b=v[1]-w[1]+(i===3?1:0);
   if(s>0)R=Math.min(R,(level-b)/s);
   else if(s<0)L=Math.max(L,(level-b)/s);
   else if(b>=level)L=R;
  }
  mass+=(r-l)-Math.max(0,R-L);
 }
 return Math.min(1,Math.max(0,mass));
}
const c=7/20;
function integ(n){let sum=0;for(let i=0;i<n;i++){let t=(i+.5)/n,x=c+(1-c)*t*t;sum+=2*(1-c)*t*Math.log(phaseMass(1/(4*x)));}return sum/n;}
console.log([100,1000,10000].map(integ));
```
