# Exact stationary digits and joint target moments for four tetrahedra
2026-12-11 · Nemenyi

The [sharp four-tetrahedral prime estimate](pollock_four_tetrahedra_only_zero_fiber_prime_bias_20261211.md) identifies the unique first-order residue exception. Here every higher digit has an exact form, and the joint singular series at any fixed shifts converges in law and in all positive moments to the product of independent Haar prime experiments. This is a theorem about the arithmetic main term only, not about actual four-term witness counts or [Pollock's five-term target](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## 1. The stationary formula

Use the equivalent congruence g(x₁)+⋯+g(x₄)=n with g(x)=x³−x and n=6N. For p≥5, let R_p(j) count the mod-p **regular** solutions at j. If 3 is a nonsquare, all solutions are regular, so the density is exactly R_p(n mod p)/p³. Otherwise choose r∈Z_p with 3r²=1. The five centers c_h=h g(r), h=−4,−2,0,2,4, are distinct mod p. Their multiplicities m_h are 1,4,6,4,1, and write η_h=χ(−1)^((4−h)/2). Then the full local density is
```
R_p(n mod p)/p³
 + Σ_h 1_(v_p(n−c_h)≥2) · (m_h/p²)(1−η_h/p²)
       · Σ_(j=0)^(v_p(n−c_h)−2) (η_h/p)^j.
```
At a center use the convergent infinite sum. In the original target coordinate divide all c_h by 6. Both the exact second-digit gate and the alternating sign when η_h=−1 matter.

To prove it, around a critical input r_i=±r put x_i=r_i+pz_i. Then
```
g(x_i)=g(r_i)+p² (3r_i) z_i²(1+p z_i/(3r_i)).
```
Replace z_i by z_i times the square root of the parenthesis that is 1 mod p. The map is congruent to the identity with an error that gains a factor p on differences, hence is a bijective isometry at every precision. A node branch contributes p^−2 times the normalized local density of a diagonal nondegenerate quaternary quadratic form at (n−c_h)/p², after the exact divisibility gate. The sign of its determinant is η_h. A quaternary form over F_p has p³−ηp points at every nonzero target and p³+η(p−1)p at zero. Lifting the regular solutions gives a=1−η/p² for a unit target and b=a(1+η/p) whenever p divides the target. The all-zero input mod p contributes an additional p^−2 times the same density at target divided by p², when divisible. This geometric recursion gives precisely aΣ_(j=0)^v(η/p)^j. The regular part outside the critical branches is constant in its first digit.

There is also a direct bridge to the [Paley–Legendre dictionary](https://github.com/eliottcassidy2000/math/commit/c53346cd51004cf390412751fa5bede41a618f6d). The zero-fiber elliptic quartic of the earlier formula, after scaling W=2X and Y=4Y', reads (Y')²=(X²−1)(4−3X²). The morphism (X,Y')↦(X²,XY') is degree two onto the quadratic twist −3 of the Legendre curve with parameter 4/3. Choosing the rational branch point X=1 as origin and translating its image makes this a 2-isogeny. Thus its Frobenius trace is χ(−3) times the trace at that fixed Paley parameter, not merely an unrelated Weil error.

## 2. Joint integer-target law

Let σ(N)=∏_p σ_p(N) in the original N coordinate. For any fixed integer shifts h₁,…,h_s, discarding the finitely many N with N+h_i≤0, there is a joint limiting distribution of (σ(N+h_i)) as N≤X is chosen uniformly. It equals the law of
```
(∏_p σ_p(U_p+h_i))_(1≤i≤s)
```
with independent Haar U_p∈Z_p. Products of any fixed nonnegative real powers have the corresponding limiting moments. In particular
```
lim_(X→∞) (1/X) Σ_(N≤X) σ(N)σ(N+h)
 = ∏_p ∫_Zp σ_p(x)σ_p(x+h) dx .
```
The one-point mean is exactly 1, since each local density integrates to 1.

Here is uniform integrability on actual integer targets, not just convergence of the independent model. For all sufficiently large p the proved sharp estimate gives
```
|log σ_p(N)| ≪ p^(-3/2) + 1_(p|N)/p.
```
The log tail for p>Y has L² average O(Y^−1/2) over integers 1≤N≤X, uniformly in X: deterministic terms sum O(Y^−1/2), while the divisor terms have second moment bounded by
```
Σ_(p>Y) p^(-3) + (Σ_(p>Y) p^(-2))².
```
This uses floor(X/d)/X≤1/d and also works for bounded shifts by enlarging the averaging interval. It works in the independent model with equality in the divisibility probabilities. Any fixed positive power of a partial or full product is uniformly bounded in average: expand its majorant C∏_(p|N)(1+C'/p) over squarefree divisors and apply the same floor inequality to obtain the finite majorant C∏_p(1+C'/p²). Hölder extends this to several shifts. The mean-value inequality for the exponential and Cauchy–Schwarz therefore let us remove the prime cutoff from all fixed joint moments, with average error O(Y^−1/2). For finitely many primes, continuity of the local factors and CRT give the Haar law, by truncating digits with uniform error. The same truncation argument gives joint weak convergence. On the Haar model the infinite product converges absolutely almost surely by the expected sum of absolute log corrections.

## 3. Exact local readout for shifted moments

At any fixed p≥5 write the stationary formula as the regular first-digit function plus a sum of ball indicators of depths d≥2 around c_h/6, with coefficients
```
(m_h/p²)(1−η_h/p²)(η_h/p)^(d−2).
```
Expand the first-digit function as a sum of depth-one indicators. To integrate a product at arbitrary fixed shifts, move the corresponding centers by minus the shifts. A family of balls of depths d_i has intersection probability p^(−max_i d_i) if their centers agree pairwise modulo p^(min(d_i,d_j)), and zero otherwise. This provides an absolutely convergent exact calculation of every integer-power local joint moment. For the two-point function all higher-digit dependence comes from the finitely many critical-center differences (including 0); the mixed terms involving depth one need only h mod p. At p=3 the two-point factor is 1, while the earlier exact p=2 factor gives 1+(4·1_(4|h)−1)/256. The stationary decomposition is a distribution on target addresses; no Gaussian independence or witness correlation is asserted.

The [reduced defect ladder](https://github.com/eliottcassidy2000/math/commit/cb7bd0192c38d7824886413a2041487af4ea883d) prompted tracking the canceled higher digits exactly instead of a bound at each prime. The [three-address carry proof](tournament_s233_three_addresses_polylog_carry_and_fiber_counts_20261211.md) suggested treating fixed first digits separately from full nested-address fibers. The [icosahedral shift law](pollock_icosahedral_critical_factor_integer_shift_correlations_20261211.md) motivates taking the integer empirical limit rather than stopping at a local Haar calculation.

## Exact replay

Raw integer counts (not floating estimates) at 19,880 residue targets compare cyclic convolution against the regular-plus-quadratic decomposition. At finite precision k≥2, a branch contributes p⁴ times the raw quadratic count modulo p^(k−2).
~~~js
const mod=(n,p)=>(n%p+p)%p;let checks=0;
for(const p of [5,7,11,13,17,19]){
 const g=x=>x*x*x-x,L=Array(p).fill(-1);L[0]=0;
 for(let x=1;x<p;x++)L[x*x%p]=1;
 const hist=(m,crit=false)=>{const h=Array(m).fill(0);for(let x=0;x<m;x++)if(!crit||!mod(3*x*x-1,p))h[mod(g(x),m)]++;return h;};
 const sq=a=>{const q=Array(a.length).fill(0);for(let i=0;i<a.length;i++)if(a[i])for(let j=0;j<a.length;j++)if(a[j])q[(i+j)%a.length]+=a[i]*a[j];return q;};
 const R=sq(sq(hist(p))),T=sq(sq(hist(p,true)));
 for(let k=1;k<=(p<=7?4:3);k++){
  const m=p**k,B=sq(hist(m)), roots=[];
  for(let x=0;x<m;x++)if(!mod(3*x*x-1,m))roots.push(x);
  const cs=roots.length?[-4,-2,0,2,4].map((h,i)=>[mod(h*g(roots[0]),m),[1,4,6,4,1][i],i%2?L[p-1]:1]):[];
  function q(n,t,e){
   if(!n)return 1;
   if(t%p)return (p**3-e*p)*p**(3*(n-1));
   const b=p**3+e*(p-1)*p;
   if(n===1)return b;
   return (b-1)*p**(3*(n-1))+(t%(p*p)?0:p**4*q(n-2,t/(p*p),e));
  }
  for(let t=0;t<m;t++){
   let c=0;for(let x=0;x<m;x++)c+=B[x]*B[mod(t-x,m)];
   let pred=(R[t%p]-(k===1?0:T[t%p]))*p**(3*(k-1));
   if(k>=2)for(const [a,b,e] of cs)if(!mod(t-a,p*p))pred+=b*p**4*q(k-2,(t-a)/(p*p),e);
   if(pred!==c)throw Error([p,k,t,pred,c]);
   checks++;
  }
 }
}
console.log(checks);
~~~
