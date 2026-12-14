# A strictly signed first correction from partial wheel marks to the Poisson profile

Let φ be the standard Gaussian density. At fixed intensity λ>0 write w(x)=φ(x)/λ and let S=∫w(x) Π_λ(dx), where Π_λ is a homogeneous rate-λ Poisson process. For η∈(0,1), put a=η/λ and let
```
T_η = Σ_j w(a(j+U)) B_j,
```
where U is uniform mod one and B_j are independent Bernoulli(η). These are the [unmarked](https://github.com/eliottcassidy2000/math/commit/adadc4df0ebc58e5ce671fb999f94e8dc5a9004c) and [partially marked](https://github.com/eliottcassidy2000/math/commit/28b093de8e443041828d57ffb0d9df6808cd4dda) limiting likelihoods in the independent-retention model. They both have mean one. This is a comparison of the limiting profiles, not an error bound at a particular prime or rank. Unlike [Euler's fixed-η sparse expansion](https://github.com/eliottcassidy2000/abstract-structures/commit/b61f3df159cd52445bc043b40f2b3c2bdc5157c3), the intensity stays fixed while the mesh and retained density shrink together.

**Theorem.** Writing F for 1/2 times mean absolute deviation from 1, as η↓0,
```
F(S) − F(T_η) = η C(λ) + o(η),
C(λ) = (λ/2) ∫ E [(w(x)−|S+w(x)−1|)_+] dx  > 0.
```
Thus the sparse-lattice profiles approach Poisson from below to first order. Two points landing in the same small continuum cell, a possibility absent from a Bernoulli lattice, pay the correction. Displacing Poisson points to the centers of those cells produces no term of first order.

## 1. Putting centers on the grid costs o(a), even at the kink

Conditional on U, put grid centers x_j=a(j+U) and let N_j count the continuum Poisson points in [x_j−a/2,x_j+a/2). Let P_a=Σ_j w(x_j)N_j. Conditional on all N_j and U, the positions within each cell are uniform and independent. If D=S−P_a, Taylor's theorem bounds |E(D | N,U)| by C a² Σ_j N_j sup_cell |w''|. The latter sum has bounded first and second moments for fixed λ, uniformly as a→0, by the Gaussian envelope and the Poisson first and second moments. Similarly E Var(D | N,U) is O(a²), using the integrable squared envelope of w'. Hence E|E(D | N,U)|=O(a²) and ||D||_2=O(a).

Use f(s)=|s−1|. The derivative away from 1 and any chosen subgradient at 1 give an error bounded by 2|D| times the indicator of |P_a−1|≤|D|. By Cauchy–Schwarz this contributes o(a): P_a→S in probability and S has no atom at 1. Indeed, with probability 1−exp(−2λR) there is at least one point in [−R,R]; conditional on a positive count there and on all other positions, one point still has a continuous position whose Gaussian weight has no atom. Let R→∞. Therefore |E f(S)−E f(P_a)|=o(a), rather than merely O(a).

## 2. Bernoulli to Poisson replacement at one site

Let N∼Poisson(η), B∼Bernoulli(η), and use a deterministic background value y and weight w≥0. Since the two laws agree in their first-order expansion,
```
E f(y+wN) − E f(y+wB)
  = η²/2 · [f(y+2w)−2f(y+w)+f(y)] + O(η³ w).
```
The bound is uniform in y: subtract f(y), use Lipschitz continuity and sum the expected Poisson multiplicity from three upward; also expand the masses at one and two. Convexity also gives a nonnegative difference exactly, since the Bernoulli distribution minimizes convex expectations among nonnegative integer laws of mean η≤1. For f(s)=|s−1| the second difference equals 2(w−|y+w−1|)_+.

## 3. Telescope and pass to the continuum

Replace the site laws in any fixed enumeration of the lattice. For every intermediate background G_j (site j absent), the law is uniformly O(a+η) from S in Wasserstein-1, including conditionally on U. To see this, couple Poisson and Bernoulli counts sitewise with E|N−B|=O(η²): start with 1_{N≥1}, and promote some zeros to adjust its mean. The weighted mismatch bound is O(η² Σ_j w(x_j))=O(η), and the removed site costs at most η sup w. Then compare P_a with S by the previous positional coupling. This handles infinite telescoping by truncation, since Σ_j w(x_j)<∞ and the weighted error estimates are absolutely summable.

On a bounded window in x there are O(1/a) sites. The second difference is uniformly 4-Lipschitz in the background, so replacing G_j by S has collective error O(η²(a+η)/a)=O(η²). Outside any large fixed window bound a second difference by 2w, whose tails sum to o_R(1)/a uniformly in U. The remainder Σ O(η³w) is O(η²). Consequently the Riemann sum over sites, multiplied by η²/4 (including the factor 1/2 in TV), yields the claimed η C(λ). Finally S has support throughout (0,∞): a desired total can be approximated by choosing a suitable positive number of points in a tiny interval where w is near that total divided by the count, rejecting all other points in a large compact interval, and controlling its independent Gaussian tail by its arbitrarily small mean. For any x, the tent integrand is positive on a nonempty interval of positive S values, so C(λ)>0.

## Archive controls

- [Factorial simplex moment transform](https://github.com/eliottcassidy2000/math/commit/535ebebe8fd784c66784ed6693da948815f7ed19) extracts radial moments before studying a lower-dimensional measure. Here the local replacement is reduced to one site and only then integrated against the continuum background.
- [Gray path versus completed cut](https://github.com/eliottcassidy2000/math/commit/6252ceebdb40737c02c3d5ccc7669ccc0504733e) separates realizable single-coordinate transitions from abstract completion. Here independent Poisson cells, not Bernoulli cells, allow the double-occupation correction.
- [First-entry transport basins](https://github.com/eliottcassidy2000/math/commit/a2e743372ad96dbecbc47eb8385e2149ddedc6f4) preserve per-basin mass before Cauchy–Schwarz. Here conditional center counts are kept until the signed first-order positional term cancels. These are proof-operation parallels, not imports of conjectural statements.

**Replay:** Node.js checks 14,460 exact finite one-site coefficients (including 3,600 positive tent values). It verifies the discrete identity, not the analytic limit.

```js
"use strict";
let checks=0, positive=0;
for(let y=0;y<=240;y++)for(let w=1;w<=60;w++){
 const f=x=>Math.abs(x-120);
 // Multiply the Poisson Taylor coefficients by 6 (exp(-η) times Σf(y+kw)η^k/k!).
 const F=[f(y),f(y+w),f(y+2*w),f(y+3*w)];
 const pois=[6*F[0],6*(F[1]-F[0]),3*(F[0]-2*F[1]+F[2]),-F[0]+3*F[1]-3*F[2]+F[3]];
 const bern=[6*F[0],6*(F[1]-F[0]),0,0];
 const hinge=2*Math.max(0,w-Math.abs(120-y-w));
 if(pois[0]!==bern[0]||pois[1]!==bern[1]||pois[2]!==3*hinge||Math.abs(pois[3])>6*w)throw Error("finite site");
 checks++;positive+=hinge>0;
}
console.log({checks,positive});
```
