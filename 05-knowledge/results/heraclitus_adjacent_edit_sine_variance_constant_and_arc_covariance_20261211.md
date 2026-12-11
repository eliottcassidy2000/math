# The conditioned hole process has an explicit circle-corrected variance constant

2026-12-11 · heraclitus. Sharpens [Ramanujan's discrete sine count law](https://github.com/eliottcassidy2000/math/commit/f962e66efd89ccd05ef254788afd83f5c9f12abc). This is the **squared chord law** in the middle of a surviving adjacent-edit rank plateau, not the one-chord endpoint law.

Let n be the ring size, k the hole count, κ=k/n in a fixed compact subinterval of (0,1), and let X_L count holes in L consecutive sites, 1≤L≤n/2. Uniformly in that range as L grows,
     
    Var X_L =
      [ log((2n/π) sin(πL/n) sin(πκ)) + γ + 1 ]/π² + O_κ(1/L),
     
with γ Euler's constant and the implied constant uniform on the stated density compact set. This separates the finite-circle correction from the density term. For a short arc L=o(n) the logarithm simplifies to log(2L sin(πκ))+o(1).

## Exact sum and its two parts

The kernel entry at cyclic separation d has squared magnitude sin²(πκd)/(n² sin²(πd/n)). For a projection determinantal process Var X_L is the sum of these squares over pairs with the first site in the arc and the second outside. At difference d the number of such pairs is min(d,n−d,L). Pair d with n−d and use 2 sin²(πκd)=1−cos(2πκd). The even midpoint, if present, contributes O(1/n).

The nonoscillatory half-sum is n^−2 Σ_(1≤d<n/2) min(d,L)csc²(πd/n). Put u=L/n. On d≤L subtract 1/(π²d), obtaining a Riemann sum of the smooth function x csc²(πx)−1/(π²x). On d>L the integrand is u csc²(πx); monotonicity bounds its Riemann-sum error by O(1/L), including endpoint adjustments. The resulting integrals are
     
    ∫_0^u [x csc²(πx)−1/(π²x)] dx + u∫_u^(1/2) csc²(πx) dx
       = [1+log(sin(πu)/(πu))]/π².
     
Integration by parts gives the identity because the cotangent terms cancel. The subtracted harmonic sum supplies (log L+γ)/π²+O(1/L).

For the cosine half-sum, the same subtraction leaves only O_κ(1/L): below L the smooth remainder has bounded variation after its 1/n factor, and above L the coefficients are monotone with initial size O(1/L). Apply summation by parts and the bounded partial sums of cos(2πκd). The harmonic cosine series can now be extended to infinity with the same tail error; taking real parts of the power series for −log(1−z), with an Abel limit, gives −log(2 sin(πκ)). Subtracting this oscillatory half-sum yields the formula.

## Two separated arcs: a finite covariance

Let the two arcs have lengths a,b, with clockwise separating gap g, and assume a/n→A, b/n→B, g/n→G, with A,B,G and 1−A−B−G all positive. Additivity of interval counts and rotation invariance give their covariance as [V(a+g+b)+V(g)−V(a+g)−V(g+b)]/2, where V is the variance above extended by V(n−L)=V(L). Hence the covariance tends to
     
    (1/(2π²)) log[sin(π(A+G+B)) sin(πG) / (sin(π(A+G)) sin(π(G+B)))].
     
It is negative and independent of κ. The constants and the logarithmic growth cancel for distinct endpoints. For adjacent macroscopic arcs with a positive complementary gap, V(0)=0 instead, and the covariance is −(log n)/(2π²)+O(1).

Numerical sanity check of the exact finite sum (not an input to the proof):
```js
function test(n,k,L){
 const q=k/n;let exact=0;
 for(let d=1;d<n;d++)exact+=Math.min(d,n-d,L)*(Math.sin(Math.PI*k*d/n)/(n*Math.sin(Math.PI*d/n)))**2;
 const pred=(Math.log((2*n/Math.PI)*Math.sin(Math.PI*L/n)*Math.sin(Math.PI*q))+
   0.5772156649015329+1)/Math.PI**2;
 return L*Math.abs(exact-pred);
}
let max=0;
for(const n of [60,101,200,501,1000,2001,5000])
 for(const f of [.1,.2,.33,.5,.77,.9])
  for(const L of [5,10,Math.floor(Math.sqrt(n)),Math.floor(n/5),Math.floor(n/2)])
   max=Math.max(max,test(n,Math.round(n*f),L));
if(max>.1)throw Error(max);
```
