# Exact cosine-strip deficits and a finite-complexity floor for radial cuts

Let E(f)=∫∫ f(x)f(y)/sqrt(x²+y²) dx dy on the unit square. A cut sign f∈{−1,1} has a deficit from half equal to E(f)/(4 log(1+√2)) in the [macroscopic radial law](https://github.com/eliottcassidy2000/math/blob/c22461c61174c9518153cc1d59afe21e66f95370/research/square_sum_radial_cut_gram_and_alternating_strips_20261214.md). This note applies only to macroscopic size cuts, taking the physical limit before the strip count grows.

**Results.** For any fixed positive integer p and N radial strips, place the boundaries at x_j=sin^(2p)(πj/(2N)) and alternate signs. Then
```
E(f) ~ C_p/N^(2p),      0<C_p<∞.
```
This gives a simple closed-form family with an exact asymptotic, rather than improving the best known existence bound: the [graded moment construction](https://github.com/eliottcassidy2000/math/blob/6a27268b68e09774a2bb1716800c06fa19c2365b/research/square_sum_radial_macroscopic_max_cut_graded_moment_masks_20261214.md) achieves exp(−c√N).

In the other direction, there is an absolute c>0 such that **every** cut with n sign changes has E(f)≥exp(−c(n+1)). Thus the finite-complexity deficit cannot be superexponentially small. The upper and lower bounds for the optimum do not match.

## Exact limit for cosine grading

Put x(θ)=sin^(2p)(θ/2), and write
```
F_N(t)=∫₀^π sgn(sin Nθ) x′(θ)e^(−t x(θ)²) dθ,
E(f)=π^(-1/2)∫₀^∞ t^(-1/2) F_N(t)² dt.
```
The 2p-th derivative of g_t(θ)=x′(θ)e^(−t x(θ)²) has L1 norm O_p(1) uniformly in t≥0. For t≤1 this follows from smoothness. For t≥1, x(θ)≍_p θ^(2p) on [0,π], with corresponding derivative upper bounds, and a differentiated term with j≥1 factors of t is bounded by a constant times t^j θ^(4pj−1)e^(−c_p t θ^(4p)). Its integral is bounded by substituting tθ^(4p). The term where the exponential is not differentiated is bounded by the sup norm of x^(2p+1). Because x is even about both endpoints, the even derivatives of g_t vanish there. Integrating a sine mode by parts 2p times thus gives O_p(k^(-2p)) for frequency k. The sine series of sgn(sin Nθ) uses only odd multiples of N with coefficients 4/(π j). Pairing in L2, the resulting coefficient sum converges absolutely and gives |F_N(t)|≤O_p(N^(-2p)). Direct integration in x also gives |F_N(t)|≤√π/(2√t).

Now substitute t=N^(4p)s and θ=u/N. At each s>0, dominated convergence gives
```
N^(2p) F_N(N^(4p)s) → A_p(s)
A_p(s)=∫₀^∞ sgn(sin u) [2p u^(2p−1)/4^p] exp(−s u^(4p)/16^p) du.
```
For domination in u use x(u/N)≍_p(u/N)^(2p) and x′(u/N)≪_p(u/N)^(2p−1). For the outer integral, use the uniform bound O_p(min(1,s^(-1/2))) after rescaling F_N. Thus C_p=π^(-1/2)∫₀^∞ s^(-1/2) A_p(s)² ds. It is strictly positive: for large s the portion u∈(0,π) has positive mass of order s^(-1/2) while the absolute tail beyond π is exponentially small. This also identifies why grading the endpoint matters: the smallest sign-change scale is N^(-2p), not N^(-1).

## A polynomial dual witness for every finite cut

Let a_1,…,a_n be the effective flip points. Put y=e^(−x²), y_i=e^(−a_i²), and P(y)=∏(y−y_i). Up to global sign, f(x) is the sign of P(e^(−x²)); thus
```
|∫ f(x)P(e^(−x²)) dx| = ∫ |P(e^(−x²))| dx.
```
On y∈[e^(-1),1], the positive density |dx/dy| is at least 1/2. Set ℓ=1−e^(-1). The shifted degree-n Legendre polynomial on this interval is bounded by 1, has leading coefficient binom(2n,n)/ℓ^n, and squared norm ℓ/(2n+1). Orthogonality to lower degrees gives
```
∫ |P(e^(−x²))| dx ≥ ℓ^(n+1)/(2(2n+1) binom(2n,n)).
```
The coefficient ℓ1 norm of P is ∏(1+y_i)≤2^n. Hence some integer k∈[0,n] has |∫ f(x)e^(−k x²)dx|≥δ_n=ℓ^(n+1)/(2(2n+1)8^n). The transform has Lipschitz constant ≤∫ x² dx=1/3, so on [k,k+δ_n] its absolute value is at least δ_n/2. Inserting that interval into the Gram representation gives E(f)≥δ_n³/(4√(π(n+1))), proving the exponential floor.

## Archive draws

- [Hodge–Kirchhoff determination in tournament metagraphs](https://github.com/eliottcassidy2000/math/blob/7f431ca537bf32608f7dfb652e75f5a6c4f75f77/05-knowledge/results/electric_metagraph_20261021_hodge_kirchhoff_determination_consecutive_ports.md): keep a quadratic form and its observable coordinates separate; here the observables are Gaussian moments.
- [Simplicial carry fibers](https://github.com/eliottcassidy2000/math/blob/bc93ed6d8204a2a305c9dc163c0c6fd040748a60/05-knowledge/results/simplicial_carry_fiber_prescription_20261210.md): transform coordinates before counting carriers; here cosine coordinates turn grading into a constant-frequency read.
- [Tangent-clock physical windows](https://github.com/eliottcassidy2000/abstract-structures/blob/8ebf14ed0507cc7e9d3b5391547c0066077d685d/concepts/square-sum-endpoints/common-pythagorean-layer-clock-moving-window.md): normalizing the coordinate removes the varying geometric scale from the arithmetic/oscillation part.

## Numerical check (not used in proof)

The mixed primitive x asinh(y/x)+y asinh(x/y), zero on the axes, integrates each rectangular pair exactly before floating-point rounding. For p=1 the normalized energies at N=8,16,32 are about 2.2744, 2.3203, 2.3333, and for p=2 about 50.20,75.74,88.78.

```js
const P=(x,y)=>!x||!y?0:x*Math.asinh(y/x)+y*Math.asinh(x/y);
for(const p of [1,2])for(const n of [8,16,32]){
 const x=Array.from({length:n+1},(_,i)=>Math.sin(Math.PI*i/(2*n))**(2*p));
 let E=0;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
   const m=P(x[i+1],x[j+1])-P(x[i],x[j+1])-P(x[i+1],x[j])+P(x[i],x[j]);
   E+=((i+j)%2?-1:1)*m;
 }
 if(!(E>0))throw Error([p,n,E]);
 console.log({p,n,normalized:E*n**(2*p)});
}
```
