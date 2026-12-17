# Remote multiplicatively spaced GRH Pick boards are unconditionally positive

For any fixed number field K and any fixed L>0, there is a finite a_0(K,L) such that **every** finite real Pick board with x_1≥a_0 and x_(i+1)/x_i≥e^L is positive definite for the actual completed Dedekind logarithmic derivative. No hypothesis on the zeros is needed. The size of the board does not enter the cutoff. It applies to exactly the matrices in the [integer-probe RH criterion](https://github.com/eliottcassidy2000/math/blob/fdec90250797423974e5f71e06e4fabeeaf8334e/05-knowledge/results/grh_real_integer_pick_matrices_20261209/README.md), not to its pair-model surrogate. In particular a fixed geometric probe spacing is not a shortcut to RH by that criterion: the unconditional positivity is a property of a tail too sparse to give the uniqueness argument.

## A uniform inverse estimate for the normalized Cauchy matrix

Set B_ij=2√(x_i x_j)/(x_i+x_j), and
```
u_i = ∏_(k≠i) (x_i+x_k)/(x_i−x_k)
P_L = ∏_(k≥1) tanh(kL/2)
S_L = 1 + 4/(exp(L/2)−1).
```
The product P_L is positive, since 1−tanh(kL/2) decays geometrically. The Cauchy identity is B⁻¹=diag(u) B diag(u). For a short verification, let A_i=2x_i u_i and expand ∏(t−x_i)/∏(t+x_i)=1−Σ A_i/(t+x_i) by its residues at −x_i. Evaluating at distinct x_i and subtracting, or differentiating at x_i for a repeated argument, gives the unnormalized inverse A_i A_j/(x_i+x_j). Rescale its rows and columns to obtain B⁻¹. The kernel is positive definite as a Gram of distinct real exponentials, or directly from that finite Cauchy identity and its determinant. Since each side of i has at most one point at log-distance between kL and (k+1)L in the ordered rank bound, |u_i|≤P_L⁻² and the row sums of B are ≤S_L. Thus
```
λ_min(B) ≥ P_L^4 / S_L.
```
This is uniform for arbitrarily many real probes, without an exact geometric lattice requirement. The rational unnormalized inverse was checked on 4,896 matrix entries in fixtures of size 1–8.

## Perturb to the actual arithmetic kernel

Put g(x)=Xi'_K/Xi_K(1/2+x), real for the Dedekind completion. The gamma terms give g(x)=(d_K/2) log x + c_K + O_K(1/x), using the [digamma asymptotic](https://dlmf.nist.gov/5.11#E2); the actual Euler sum is O_K(2^(-x)) on this tail and the rational terms are O(1/x). For x≥a sufficiently large this gives g(x)≫_K log a, and |g(x_i)−g(x_j)|≪_K 1+δ with δ=|log(x_i/x_j)|. Normalize the actual Pick matrix by the diagonal congruence with factors √(x_i/g(x_i)). Its entries are
```
B_ij · (g(x_i)+g(x_j))/(2√(g(x_i)g(x_j))).
```
For positive u,v bounded below by m, the excess factor equals (√u−√v)^2/(2√uv)≤(u−v)^2/(8m²). As B_ij≤2 exp(−δ/2), the entrywise perturbation is bounded by a K-dependent multiple of exp(−δ/4)/(log a)^2 (absorb (1+δ)^2 into the other exponential factor). The absolute row-sum bound is therefore
```
||perturbation|| ≪_K (1+2/(exp(L/4)−1)) / (log a)^2.
```
Choose a so this is less than P_L^4/S_L. Positive definiteness survives and the congruence preserves it. This supplies an explicit inequality sufficient for the cutoff using any certified constants in the elementary arithmetic and archimedean estimates. It does not claim sharpness as L tends to zero.

## What this does not let one prove

A log-separated sequence has Σ 1/x_i<∞. The [original positive-real uniqueness argument](https://github.com/eliottcassidy2000/math/blob/fdec90250797423974e5f71e06e4fabeeaf8334e/05-knowledge/results/grh_real_integer_pick_matrices_20261209/README.md) requires a divergent sum. Changing L and relocating all probes to an ever more distant tail does not certify positivity on any fixed integer prefix. The distinction is genuine even as a test on meromorphic functions: `log(1+z)+1/(z−r)+1/(z+r)` for r>0 has an interior pole but satisfies the same tail estimates and hence all sufficiently remote, fixed-L separated positivity checks. This synthetic function is not asserted to be an L-function.

Thus sparse positivity can be proved unconditionally and even uniformly, whereas a GRH proof still requires a condition covering a non-Blaschke sampling set (or an equivalent unconditional arithmetic bound). This complements the [finite prime cutoff error](https://github.com/eliottcassidy2000/math/blob/fdec90250797423974e5f71e06e4fabeeaf8334e/research/grh-pick-prime-tail-cauchy-order-uniform.md): improving computational precision on the sparse class alone does not supply the missing direction.

```js
const gcd=(x,y)=>{x=x<0n?-x:x;y=y<0n?-y:y;while(y)[x,y]=[y,x%y];return x};
const F=(x,y=1n)=>{let g=gcd(x,y)*(y<0n?-1n:1n);return [x/g,y/g]};
const mul=([a,b],[c,d])=>F(a*c,b*d),plus=([a,b],[c,d])=>F(a*d+b*c,b*d);
let n=0;for(let N=1;N<=8;N++)for(let j=1;j<=24;j++){
 const x=Array.from({length:N},(_,i)=>BigInt(j*(i+1)+i*i+1)),A=x.map(t=>x.reduce((v,q)=>mul(v,t===q?F(t+q):F(t+q,t-q)),F(1n)));
 for(let i=0;i<N;i++)for(let j=0;j<N;j++){
  let v=F(0n);for(let k=0;k<N;k++)v=plus(v,mul(mul(A[k],A[j]),F(1n,(x[i]+x[k])*(x[k]+x[j]))));
  if(v[0]!==BigInt(i===j)||v[1]!==1n)throw [N,i,j];
  n++;
 }
}
console.log(n);
```
