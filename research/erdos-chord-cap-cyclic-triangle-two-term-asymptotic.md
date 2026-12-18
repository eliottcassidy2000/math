# The chord staircase has an explicit second cyclic-triangle term

Use the [radius-tip chord tournament](https://github.com/eliottcassidy2000/math/blob/ea720f8020b2b6a2a41c68983c67e060df600cde/research/outer-chord-gauss-tournament-collatz-triangle-cutoff.md) on 0,…,R: reverse a<b when a+b>R and a²+b²≤R². The chord and the circle give two different cut boundaries. For integer R tending to infinity, its number of cyclic triples is

    T(R) = (π/6 + 3√3/4 − √2/3 − 4/3) R³
           + (−1/2 + √3/8 + π/12) R² + o(R²).

This is a weighted statistic of the named reversed arcs. It does not give a Gauss circle error bound or count Hamiltonian paths.

## Exact row sum and the change of boundary

In a triple a<t<b, the three reversal flags in the order (a,t),(a,b),(t,b) are consecutive if nonempty: the chord test changes from false to true, the circle test true to false. Only the cyclic pattern 010 is then possible. For a reversed long edge (a,b), the allowed middle sites are u<t≤R−a, with u=⌊√(R²−b²)⌋. Thus the contribution is max(0,R−a−u).

Only rows b>R/√2 can contribute. Set L=R−b and H=min(u,R−u); then u<b and H≥L, and the row contributes

    n(b−u) − n(n+1)/2,   n=H−L.

Including a=H when R−u is smaller merely includes a zero term. Let x=b/R, v=√(1−x²), and let θ={Rv}. Define n_0(x,v)=min(v,1−v)+x−1 and f(x,v)=n_0(x,v)(x−v)−n_0(x,v)²/2. The exact row formula equals

    R² f(x,v) − R [ θ f_v(x,v) + n_0(x,v)/2 ] + O(1).

The expansion is uniform here; f is piecewise quadratic in v with matching first derivatives at v=1/2, and n_0 is Lipschitz. The threshold v=1/2 is where the circle stops bounding the useful start a on the same side as the chord-exclusion condition.

## Why the floor has an average contribution

The fractional parts θ are uniformly distributed on each compact x-interval inside [1/√2,1). Here is a short exponential-sum argument. Fix nonzero integer h, split into blocks of length ⌊R^(1/3)⌋, and Taylor-expand h√(R²−b²) in each block. Its second derivative is O_h(1/R) on the compact interval, so the phase error per term is O_h(R^(−1/3)). The linear slope h·(−x/√(1−x²)) is strictly monotone with derivative bounded away from zero and has bounded range there. Discard blocks whose initial slope lies within R^(−1/12) of an integer: these use o(R) sites. Every other block has geometric-sum magnitude O(R^(1/12)), so the full exponential sum is o(R). Weyl's criterion gives the assertion, including the mean 1/2 of the sawtooth. Approximation by step weights gives the weighted version for the bounded derivative f_v; the deleted terminal interval can have arbitrarily small measure.

The leading Riemann sum has no order-R² endpoint term. Indeed x ↦ f(x,√(1−x²)), extended by zero below 1/√2, is absolutely continuous and vanishes at 0 and 1. Subtract the integral from the grid sum and integrate its L¹ derivative against the bounded grid sawtooth: approximation of that derivative by step functions shows the residual tends to zero after removing the mean-sawtooth endpoint term, which is zero. Therefore the first coefficient is ∫ f dx and the second is −(1/2)∫(f_v+n_0) dx.

On 1/√2≤x≤√3/2 one has f=1/2−xv and f_v+n_0=0. On √3/2≤x≤1 one has f=2x²−2−xv+2v and f_v+n_0=1−2v. These integrals give the displayed constants. The cancellation on the first interval is why treating all reversed cells as interchangeable misses the second term.

## Checks and scope

The scaled residual [T(R)−c₃R³]/R² is approximately −0.030125 at R=1,000, −0.024694 at R=10,000 and −0.022628 at R=100,000, approaching c₂≈−0.021694. The sum and direct small triple checks are reproducible below.

```js
function triangles(R) {
 let total=0;
 for(let b=0;b<=R;b++){
  const z=R*R-b*b; let u=Math.floor(Math.sqrt(z));
  while((u+1)*(u+1)<=z)u++;
  while(u*u>z)u--;
  const n=Math.min(b-1,u,R-u)-(R-b);
  if(n>0)total+=n*(b-u)-n*(n+1)/2;
 }
 return total;
}
function brute(R){
 const e=(a,b)=>a+b>R&&a*a+b*b<=R*R;
 let s=0;for(let b=0;b<=R;b++)for(let t=0;t<b;t++)for(let a=0;a<t;a++)
  if(e(a,b)&&!e(a,t)&&!e(t,b))s++;
 return s;
}
for(let R=1;R<=90;R++)if(brute(R)!==triangles(R))throw Error('row formula');
console.log([1000,10000,100000].map(triangles));
```

The [signed Collatz arc calculation](https://github.com/eliottcassidy2000/math/blob/ea720f8020b2b6a2a41c68983c67e060df600cde/research/erdos-circle-staircase-seven-norm-and-collatz-chord.md) retains a named mark in the cap; the present result aggregates the weight of every arc. Using it for orbit crossings or the Chan–Pak realization question would require a further position-sensitive step.
