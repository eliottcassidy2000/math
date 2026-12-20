# After-span adjacency wheel: a signed law at several deadlines

This extends the [one-deadline correction](https://github.com/eliottcassidy2000/math/blob/20307082178bfcf57319bfdd054009366ab688b6/research/gilbreath-after-span-wheel-signed-poisson-correction.md) and quantifies the [late-hit point-process law](https://github.com/eliottcassidy2000/abstract-structures/blob/521643edca148f9982b6b614b91175a29c9e8e0a/abstract-concepts/gilbreath-adjacency-last-hit-point-process.md) at any fixed number of deadlines. This is conditional on an early CRT phase, not a model of consecutive prime frequencies.

Fix that phase with j uncovered offsets and k protected marks. At each subsequent prime larger than the span, a named hole is hit with probability b_p=1/(p−k), with at most one hit per draw, independently across primes. At deadlines Y₁≤…≤Y_d let U_l be the count still uncovered. Put
```
λ_l = j ∏_{p≤Y_l}(1−b_p),  K_l = 1/j + Σ_{p≤Y_l} b_p²,
x_l = λ_l (z_l−1) ∏_{h<l} z_h.
```
Products and sums here use only the subsequent primes. For fixed d and bounded λ₁ the joint probability generating function is
```
G(z) = exp(Σ_l x_l) [1 − ½ Σ_{i,l} K_min(i,l) x_i x_l] + R(z),
Σ_α |[z^α] R| = O(j^−2).
```
The diagonal reproduces the one-deadline law. In particular the mixed term does not use the later cutoff's square sum: two distinct holes compete only up to their earlier deadline. The leading law has independent Poisson counts for successive disjoint hit intervals and for the final tail, with means λ_l−λ_(l+1) and λ_d. The correction is a signed measure, not an independent-noise model.

**Exact covariance.** Write D_i = 1−(1−1/j)∏_{p≤Y_i}(1−b_p²/(1−b_p)²). For i≤l,
```
Cov(U_i,U_l) = λ_l − λ_i λ_l D_i
              = (λ_l/λ_i) Var(U_i).
```
Indeed equal names give λ_l in the uncentered mixed moment, and distinct ordered names contribute λ_i λ_l(1−D_i). This also follows from the exact conditional mean E(U_l | U_i)=λ_l U_i/λ_i. One can substitute D_i for K_i throughout the signed law, since D_i=K_i+O(j^−2). Thus the means and marginal variances through the observed deadlines determine the whole joint correction, with no extra fitted covariance parameter.

## Proof

For one named hole, write I_l for its survival indicator at Y_l. Its contribution to the generating function is 1+Σ_l (z_l−1)(∏_{h<l}z_h) I_l: if the last survived deadline is m, the sum telescopes to ∏_{l≤m}z_l. On expanding over all j names and grouping by r assigned deadlines, the exact generating function sums over ordered deadline lists l₁,…,l_r with weight (∏_a x_(l_a))/r! times
```
H = (j)_r/j^r ⋅ ∏_p (1−m_p b_p)/(1−b_p)^m_p,
m_p = number of assigned deadlines containing p.
```
Set H=0 for r>j. Each factor is between zero and one. Since the positions fit in the span, p−k≥j; the denominators are distinct integers, so Σ b_p²=O(1/j), Σ b_p³=O(1/j²). For r≤j^(1/4), expand the logarithm:
```
log H = − Σ_{a<b} K_min(l_a,l_b) + O((r+1)^3/j²).
```
The distinct-name factor charges 1/j per pair and the draw factor charges b_p² per pair whose deadlines both contain p. Exponentiation replaces H by 1−Σ_{a<b} K_min(l_a,l_b), with error O((r+1)^4/j²). On any fixed polydisc |z_l|≤2 we have Σ_l |x_l|=O_d(λ₁). The factorial tail for r>j^(1/4) is smaller than any power of j, even after the polynomial pair factor. Summing the remaining errors gives O(j^−2) uniformly there; summing the marked-pair term gives the displayed correction. Cauchy's coefficient bound on the radius-two polydisc multiplies the uniform error by at most Σ_α 2^(−|α|)=2^d, proving the stated signed error bound.

## Replay

The following numerical test uses every distinct integer denominator d≥j, a stronger finite test harness than the prime-indexed special case. It propagates the exact Markov rule for the count (using floating point), inserts z₁^U₁ at the first cutoff and reads z₂^U₂ at the second. At j=256 the raw error is about 0.001821, the corrected error about 0.00000768.

```js
const run=(j,z1,z2)=>{
  let v=Array(j+1).fill(0);v[j]=1;
  const step=(v,d)=>{let w=v.map((q,k)=>q*(1-k/d));for(let k=1;k<=j;k++)w[k-1]+=v[k]*k/d;return w;};
  let s=1,A=0,d=j;
  for(;j*s>2;d++){v=step(v,d);s*=1-1/d;A+=1/d**2;}
  const l1=j*s,K1=1/j+A;v=v.map((q,k)=>q*z1**k);
  for(;j*s>1;d++){v=step(v,d);s*=1-1/d;A+=1/d**2;}
  const l2=j*s,K2=1/j+A;
  const exact=v.reduce((a,q,k)=>a+q*z2**k,0);
  const x=l1*(z1-1),y=l2*z1*(z2-1);
  const P=Math.exp(x+y),Q=P*(1-(K1*x*x+2*K1*x*y+K2*y*y)/2);
  return [j,Math.abs(exact-P),Math.abs(exact-Q),j*j*Math.abs(exact-Q)];
};
for(const j of [16,32,64,128,256])console.log(run(j,0.4,0.7));
```
