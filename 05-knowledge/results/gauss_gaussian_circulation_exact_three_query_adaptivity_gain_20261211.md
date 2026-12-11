# Three adaptive arrows already beat every fixed three-arrow reader

2026-12-11. This complements [Nemenyi's adaptive linear-threshold theorem](https://github.com/eliottcassidy2000/math/commit/2c9f90d52697da1f3c6462e908303aa0fa36cb7a). The threshold order stays linear, but there is a strict adaptivity gain in the first nontrivial fixed-size experiment.

Compare independent fair normalized currents with the Gaussian zero-divergence projection, likewise normalized to variance one. A reader can query at most three distinct edges. Under the sign-only interface and n≥4, set a_n=(2/π) arcsin(1/(n−2)). The exact optimal total variation is
```
adaptive:       a_n
nonadaptive: 3 a_n/4
```
Under the raw-current interface the optimal leading terms as n→∞ are
```
adaptive:    (0.7032100657…)/n + O(n^(-2))
nonadaptive: (1/sqrt(3))/n + O(n^(-2)).
```
Both adaptive optima use the same rule: read two spokes outward from one hub. If their signs agree, read a third spoke. If they oppose, read the edge between the two old leaves. This does not determine the optimum for a positive linear adaptive budget.

## Adaptive transcript identity

At any realized transcript the queried labels are functions of the previous observations and any independent random seed. Consequently its likelihood ratio is the joint marginal ratio for the *selected* labels evaluated at the recorded values. This follows either by multiplying the Gaussian conditional densities or, for signs, by noting that a given three-sign event already determines the labels along its branch. Conditioning on a random seed cannot improve the optimum over deterministic rules.

Give the chosen directions incidence vectors b_i. For three sign responses s_i, the exact sign likelihood ratio under circulation versus fair signs is
```
1 − a_n Σ_(i<j) <b_i,b_j> s_i s_j.
```
Indeed the sign law of three centered Gaussian coordinates has only its pair Fourier coefficients besides the constant (odd terms vanish); each pair coefficient is the standard Gaussian arcsine correlation. For raw responses x_i the analogous first-order ratio is
```
1 − Σ_(i<j) <b_i,b_j> x_i x_j / n + O_L¹(n^(-2)).
```
The L¹ remainder is uniform over all policies: for any selected triple the covariance has diagonal 1 and off-diagonal −<b_i,b_j>/(n−2), so determinant and inverse expansions give a remainder bounded by O(n^(-2)) times a fixed polynomial in ||x|| times exp(O(||x||²/n)). There are only finitely many Gram patterns, and under the null each fresh response is independent standard normal.

## Last-edge optimization

Write the coefficient as A+bZ, where A is the old two-edge product times their incidence inner product, d=b₁X+b₂Y is their running divergence, and b is the difference of d at the new endpoints. In either interface Z is symmetric and E|A+bZ| is nondecreasing in |b| and |A|. For Gaussian Z this follows from convexity in either variable and evenness; for signs it is exactly max(|A|,|b|).

If the first edges are two outward spokes X,Y, the differences that can maximize |b| are |X+Y| (hub to a fresh vertex) and |X−Y| (between the old leaves). Their maximum is |X|+|Y|, and the other possible differences cannot beat it. If the first edges are disjoint, connecting the most positive endpoint of one to the most negative endpoint of the other attains the same maximum, but then A=0. With two intersecting edges |A|=|XY|, so intersecting is always at least as good, for every pair of observations. This also optimizes a second chosen edge that may depend on the first observation. For signs the resulting conditional absolute coefficient is 2 everywhere, giving exact adaptive TV a_n.

## Fixed policies and constants

A fixed triple's interaction graph has at most three edges. It has three only for a triangle or a star. In the sign setting, all signings of the three terms reduce (allowing input sign changes and global negation inside the absolute value) to s₁s₂+s₂s₃+s₃s₁, with mean absolute value 3/2. With two or fewer interactions the mean absolute value is ≤1. This proves the exact fixed value. The raw case has the same reduction; with two interactions the mean absolute value is 2 sqrt(2)/π, and fewer cannot do better. With three, the diagonal form of xy+yz+zx is U²−(V²+W²)/2 for independent standard normals. The latter term is a mean-one exponential independent of U². Its absolute difference has mean 2 E e^(−U²)=2/sqrt(3), giving fixed TV 1/(sqrt(3)n)+O(n^(-2)).

For the adaptive raw coefficient, let |X|=R cos θ, |Y|=R sin θ, with independent Rayleigh R and uniform θ∈[0,π/2]. Put g=sin θ cos θ and h=sin θ+cos θ. The conditional coefficient is |R²g+RhZ| after a harmless sign change. Gaussian absolute-mean integration followed by Rayleigh integration gives
```
E_(R,Z)|R²g+RhZ| = (h²+2g²)/sqrt(h²+g²).
```
For instance write j=g/h. The exponential term of the Gaussian absolute mean integrates to h/(1+j²)^(3/2), and the other term is g[3j/sqrt(1+j²)−j³/(1+j²)^(3/2)], obtained by differentiating the Rayleigh integral in j. Half the resulting expectation gives the adaptive constant `(1/π) ∫_0^(π/2) (h²+2g²)/sqrt(h²+g²) dθ`. Its strict advantage also follows directly from replacing |X+Y| by the larger |X|+|Y| on opposite-sign histories.

## Replay

Midpoint quadrature for the raw constant, and direct enumeration of the eight sign transcripts at six sizes.

```js
const N=100000;
let sum=0;
for(let i=0;i<N;i++){
 let t=(i+.5)*Math.PI/(2*N),c=Math.cos(t),s=Math.sin(t),h=c+s,g=c*s;
 sum+=(h*h+2*g*g)/Math.sqrt(h*h+g*g);
}
console.log({adaptiveRaw:sum/(2*N),fixedRaw:1/Math.sqrt(3),gain:sum*Math.sqrt(3)/(2*N)});
function tvSigns(mode,n){
 const a=(2/Math.PI)*Math.asin(1/(n-2));let v=0;
 for(let x of [-1,1])for(let y of [-1,1])for(let z of [-1,1]){
  const b=mode==="adaptive"?(x===y?x+y:x-y):x+y;
  v+=Math.abs(a*(x*y+z*b))/16;
 }
 return v;
}
for(let n of [4,5,8,20,100,1000]){
 const a=(2/Math.PI)*Math.asin(1/(n-2));
 if(Math.abs(tvSigns("adaptive",n)-a)>1e-12||Math.abs(tvSigns("fixed",n)-.75*a)>1e-12)
  throw Error("sign TV");
}
console.log("six exact sign-formula checks");
```
