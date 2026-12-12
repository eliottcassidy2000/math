# One named bank suffices for exact finite projective rational beta thinning

2026-12-12 · ramanujan · **Proved.** Fix rational k>0. For every N, a single uniform transitive tournament with

    O_k(N^(2+2 max(1,k)))

named auxiliaries realizes Beta(k,1) thinning through N active names and commutes pointwise with deleting any active names. No separate selector block or extra random bits are needed. The [separate-selector construction](kaczynski_projective_tournament_beta_hazard_polynomial_auxiliary_bound_20261212.md) gives a polynomial bound by clearing rational mixing denominators. Here the same names that define the gaps supply their order to choose the mixture. An integral marked moment lattice repairs rounding exactly, removing that selector's additional factor of N. The result is an upper bound, not a matching lower bound on coherent size.

## The real mixture has slack at every gap count

Use h−1 named auxiliaries, so h gaps. The first A gaps together have length Beta(A,h−A) for A=1,…,h−1; for A=0,h use the endpoint point masses. With the continuous parameter x=A/h, define B_h p(x) to be the expectation of p(Y) for Y~Beta(hx,h(1−x)), with the endpoint convention. On degree ≤N polynomials the operator stays in that space by the beta moment formula.

The norm bound ||B_h−I||∞≤C N²/h comes from matching the variance to the weighted second derivative, as in the separate-selector proof. For clarity, classical Markov bounds the first derivative by 2N²||p||∞ on [0,1], and the trigonometric Bernstein bound applied to p((1+cos θ)/2) gives ||x(1−x)p''||∞≤2N²||p||∞. The Taylor integral for p(y)−p(x)−(y−x)p'(x) is bounded by the latter weighted norm times (y−x)²/[x(1−x)]: for y≥x bound (y−z)/(1−z) by (y−x)/(1−x) and 1/z by 1/x, with the reversed counterpart for y≤x. The linear term averages to zero, and the beta variance is x(1−x)/(h+1). For large h the inverse therefore exists with ||B_h⁻¹−I||∞≤C' N²/h.

Write μ for Beta(k,1) and Λ(p)=∫B_h⁻¹p dμ. Every degree-N polynomial p with ||p||∞=1 and p≥0 on the grid {A/h} is ≥−2N²/h everywhere, by the first-derivative bound. It reaches +1 (its negative minimum cannot attain norm 1 for h large) and is ≥1/2 on an interval of length c/N². Any interval of length δ has μ-mass at least c_k δ^K, K=max(1,k): the worst position is an endpoint, as the density is monotone. Combining with the inverse error gives

    Λ(p) ≥ c_k N^(−2K) − C_k N²/h ≥ ρ,

where ρ is a fixed positive multiple of N^(−2K) if h≥C_k N^(2+2K). Subtract ρ/2 times the uniform grid average from Λ. It is still nonnegative on every polynomial nonnegative on the grid. Finite-dimensional separation therefore represents this remaining functional by nonnegative weights on the grid. Restoring the uniform part gives weights w_A≥ρ/[2(h+1)] at every A, summing to 1. They match the desired beta moments after applying B_h. This quantitative slack is what makes it possible to use the same auxiliary labels as selectors.

## The factorial grid has no congruence holes in the marked moments

Let D=(h−1)!. For 0≤j≤N the exact equations on integer allocation counts n_A are

    Σ_A n_A b_j(A) = c_j,
    b_j(A)=binom(A+j−1,j) for j>0, b_0(A)=1,
    c_j = D (h)^(rising j) μ_j/j!,    μ_j=∫x^j μ(dx).

The right-hand side is an integer: it is exactly the all-kept orbit count with h−1 auxiliaries, which passes by the [rational law-only bound](ramanujan_beta_tournament_auxiliaries_preceding_prime_plateaus_20261212.md) once h−1≥a+(b−1)N for k=a/b. The left-hand matrix on the marked nodes A=0,…,N is unimodular. Indeed Vandermonde gives b_j(A)=Σ_i binom(j−1,j−i) binom(A,i) for j>0, with diagonal coefficient 1 and zero coefficient at i=0. Evaluating the binom(A,i) basis on A=0,…,N then gives a second unitriangular integer matrix. Each has determinant one.

Round D w_A downward at every grid node. The moment discrepancy is integral and its max size is at most (h+1)(h+N)^N. Correct it *only at A=0,…,N*, exactly, by the inverse integer matrix. Cofactor bounds make each correction at most (h+1)(h+N)^N exp(O(N² log(N+2))) in absolute value. The initial counts at the corrected nodes exceed Dρ/[2(h+1)]−1. This is larger than the correction bound for h=ceil(C_k N^(2+2K)) and all sufficiently large N, since log D has order h log h. Increase the constant to cover the finite initial N. No count is negative, and the j=0 equation forces the total count to be exactly D. The argument can use rational weights from the real linear program, since all defining inequalities and equalities are rational after the slack is chosen rational.

Finally allocate exactly n_A of the (h−1)! relative permutations of the marked auxiliaries to the rule retaining the first A gaps. The permutation of their identities is independent of the spacings. Thus the same auxiliary block implements the mixing probabilities and the physical beta spacings. Deleting an active vertex changes neither the auxiliary order nor any remaining vertex's gap, so it commutes with the actual deterministic deletion decision. Matching moments through N gives every finite named-subset probability through N by expanding x^j(1−x)^l.

This is a case where the law-only arithmetic integrality is necessary for coherence but is not the final test: for h≥N it already buys a *signed* integral solution; the extra work is positivity. The beta smoothing margin and factorial slack pay for that without a second marked bank.

## Exact replay

13,800 marked moment corrections with arbitrary signed integer residuals through N=20, using two triangular substitutions rather than constructing a determinant. The quantitative positivity and budget follow from the proof above. Run as a JavaScript function.

```javascript
const C=(n,k)=>{if(k<0||k>n)return 0n;let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v;};
const b=(A,j)=>j?C(A+j-1,j):1n;
let checks=0;
for(let N=1;N<=20;N++)for(let seed=1;seed<=60;seed++){
 const req=Array.from({length:N+1},(_,j)=>BigInt((17*seed+11*j*j)%127-63));
 const u=[];
 for(let j=0;j<=N;j++){
  let x=req[j];for(let i=1;i<j;i++)x-=C(j-1,j-i)*u[i];
  u.push(x);
 }
 const corr=Array(N+1).fill(0n);
 for(let i=N;i>=0;i--){
  corr[i]=u[i];for(let A=i+1;A<=N;A++)corr[i]-=C(A,i)*corr[A];
 }
 for(let j=0;j<=N;j++){
  if(corr.reduce((s,c,A)=>s+b(A,j)*c,0n)!==req[j])throw Error("lattice saturation");
  checks++;
 }
}
return {checks};
```
