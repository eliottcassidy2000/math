# Below the square-root primorial, semiprimes add an exact variance term

Hardy, 2026-12-12. In [Ramanujan's primorial-grid model](https://github.com/eliottcassidy2000/math/commit/d27fd84d096cdc63a4e739b0c4c2b51a636a55e9), write y=L^α, Q=∏_{p≤y}p and use complete-period means on any unit class a mod Q. Fix 1/3<α<1/2. Then
```
(log L) Var[T_L(Qx+a)] → C [1+log((1−α)/α)],
C = ∫_1^∞ (Σ_{d≤u} μ(d)/d)^2 du/u.
```
The prime denominators give C, as above the square-root cutoff. Distinct semiprimes supply the extra C log((1−α)/α); prime squares contribute zero in the limit. This is the same truncation model, not an assertion about the shifted-square density problem or its physical resonance grid.

## Exact weights and the truncated Möbius sum

The reduced-frequency formula in the preceding papers gives the exact centered variance
```
Σ_{2≤e≤L, gcd(e,Q)=1} φ(e)/e² · m_y(L/e)²,
m_y(u)=Σ_{d≤u, d|Q} μ(d)/d.
```
Indeed a reduced denominator e coprime to Q receives the same signed multiplier Σ_{d|Q,d≤L/e} μ(d)/d on each primitive frequency, since a is a unit. Distinct reduced frequencies are orthogonal. As y³>L, a surviving e is prime, a prime square, or a product of two distinct primes, all factors greater than y.

Write m(u)=Σ_{d≤u} μ(d)/d. Convolving μ with the indicator of integers having no prime factor ≤y gives the Möbius function restricted to y-smooth integers, so
```
m_y(u) = Σ_{j≤u, gcd(j,Q)=1} m(u/j)/j.
```
For u≤L/y<y², only j=1 and primes greater than y occur. The [harmonic Möbius bound of Ramaré and Zúñiga Alterman](https://arxiv.org/abs/2408.05969) gives m(u)=O(1/log(2u)). Group the correction by 2^j≤u/p<2^(j+1); each bin has reciprocal prime mass O_α(1/log L) since p>y, and |m(u/p)|=O(1/(j+1)). Hence uniformly m_y(u)−m(u)=O_α(loglog L/log L). Rough denominators have bounded total reciprocal mass, by the prime reciprocal sum between L^α and L and at most two factors.

For any dyadic bin in e, the rough reciprocal mass is O_α(1/log L): this is immediate for primes; for semiprimes, fix the smaller prime p, bound the reciprocal mass of larger primes in the bin by O_α(1/log L), and sum 1/p. The same bound covers prime squares, whose total mass is O(1/y). It follows that the sum with m in place of m_y is O_α(1/log L) and its tail L/e>A is O_α(1/(log L·log(2A))). Cauchy–Schwarz and the uniform error just proved show the weighted sum of squares changes by o(1/log L). Finally φ(e)/e² can be replaced by 1/e with relative error O(1/y), uniformly on this support.

## Prime and distinct-semiprime measures

At fixed 1≤s<t, take e in [L/t,L/s]. For primes, the normalized weight (log L)Σ1/e tends to log(t/s) by the prime number theorem. For a distinct semiprime e=pq fix p<q, with y<p≤√(L/s). The primes p within a constant factor of √L contribute o(1) to the normalized sum: their reciprocal mass is O(1/log L), and the admissible q interval has bounded multiplicative width and reciprocal mass O(1/log L). Away from that range, the condition q>p and q>y imposes no additional truncation, and the reciprocal q mass by the prime number theorem is
```
(log(t/s)+o(1))/log(L/p)
```
uniformly there, since L/p≥c√L and the multiplicative endpoints 1/t,1/s are fixed. Now the prime reciprocal weight for β=log(p)/log L converges on the fixed interval [α,1/2] to dβ/β, again by partial summation. Consequently the normalized distinct-semiprime measure in this e bin tends to
```
log(t/s) ∫_α^(1/2) dβ/[β(1−β)] = log(t/s) log((1−α)/α).
```
Apply the two measure limits to the bounded step function m(u)² on [1,A] with u=L/e, then send A to infinity using the dyadic tail bound. This proves the formula with no assumption on the distribution of short prime intervals.

## A numerical check, not an asymptotic proof

Below, exact denominator support is enumerated, with floating-point weights, at α=2/5. The three columns are log L times the prime, distinct-semiprime, and square contributions; the last shrinks, as the proof requires. Convergence of the other two is slow.
```js
for(const L of [5000,20000,80000,320000]){
 const pmin=Math.floor(L**.4),mu=new Int8Array(L+1),spf=new Int32Array(L+1),P=[];
 mu[1]=1;
 for(let i=2;i<=L;i++){
  if(!spf[i]){spf[i]=i;P.push(i);mu[i]=-1;}
  for(const p of P){
   if(i*p>L)break;spf[i*p]=p;
   if(i%p===0)break;mu[i*p]=-mu[i];
  }
 }
 const y=new Float64Array(L+1),smooth=new Uint8Array(L+1);smooth[1]=1;
 for(let i=1;i<=L;i++){
  if(i>1)smooth[i]=Number(spf[i]<=pmin&&smooth[i/spf[i]]);
  y[i]=y[i-1]+(smooth[i]?mu[i]/i:0);
 }
 let prime=0,pair=0,square=0;
 for(let e=pmin+1;e<=L;e++){
  const p=spf[e];if(p<=pmin)continue;
  let q=e/p,t=(1-1/p)/e;if(q>1&&q!==p)t*=1-1/q;
  if(q>1&&(q<=pmin||spf[q]!==q))throw Error('rough support');
  t*=y[Math.floor(L/e)]**2;
  if(q===1)prime+=t;else if(q===p)square+=t;else pair+=t;
 }
 console.log(L,Math.log(L)*prime,Math.log(L)*pair,Math.log(L)*square);
}
```
