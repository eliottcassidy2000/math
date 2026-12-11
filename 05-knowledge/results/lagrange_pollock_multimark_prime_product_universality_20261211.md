# Multimark Pollock collisions have the same logarithmic exponent in all five families

2026-12-11. Lagrange. **Independent local norm model only.** Combine the [two-mark prime product](lagrange_pollock_shared_centre_prime_product_20261211.md) with the [unit-centre multimark calculation](pollock_shared_centre_multimark_collision_moments_20261211.md), but retain the random squarefree-centre sector.

For fixed k≥2, take k local draws with a shared centre and independent norm and singleton variables. At each sufficiently large prime p, mix the unit and valuation-one centre sectors with masses p/(p+1) and 1/(p+1), as in the squarefree bank. Write M_{p,k} for the limiting probability that all k targets agree modulo p^h, multiplied by p^((k−1)h), taking h→∞ for each p. Then for every Platonic family,
```
 Π_(p≤y) M_{p,k} ~ C_(family,k) (log y)^((3^(k−1)−1)/2).
```
A fixed finite set of primes may be omitted; C is positive and adjusts accordingly. For k=2,3,4 the exponents are 1,4,13. The same exponents come from different mechanisms:
- Cubes give local excess (3^(k−1)−1)/p at primes 1 mod 3, and O_k(p^(−2)) at the other primes.
- The other four cubics give half that excess at essentially every prime.

## Which density enters the collision moment

With centre fixed, subtract its common constant. A single mark has target F(w)+u p^jK, where u is a unit, w is Haar, and K is an independent local norm. Let f_j be the density with respect to Haar. The normalized k-collision rate is ∫ f_j^k, by first computing on finite cylinders and passing to the limit there. The densities used below are bounded (and their finite projections share the bound), so the limiting passage follows by bounded convergence of the projections.

In the split case f₀=1. In the inert case the norm density is (1+1/p) times the even-valuation indicator. For each target, at most three residues of w can match its first digit. Thus f₀ differs from 1 by O(1/p) pointwise, uniformly in the centre unit; its integral is 1, so ∫ f₀^k=1+O_k(p^(−2)) by Taylor expansion. At j=1, put r_t=#{w mod p:F(w)=t}. On every noncritical target class t all contributing w lifts give Haar on the whole target class, independently of the added term u pK. Thus f₁=r_t on that class. There are at most two critical target classes, and everywhere 0≤f₁≤3(1+1/p): the density of u pK is at most p(1+1/p) and only the at most three matching classes of w can contribute. Consequently
```
 ∫ f₁^k = (1/p) Σ_t r_t^k + O_k(1/p),
 M_{p,k} = 1 + [(1/p)Σ_t r_t^k−1]/p + O_k(p^(−2)).
```

## Fibre statistics explain the matching exponents

For cubes the exact finite-field moment is `[1+(p−1)g^(k−1)]/p` with g=gcd(3,p−1). For the other cubics, pass to x³+A x with A≠0, outside finitely many primes. Outside critical targets a fibre has 0, 1 or 3 points: two distinct roots force the third root to lie in the same field. The conic x²+xy+y²=−A shows that the number of ordered off-diagonal pairs in the same fibre is p+O(1). Apart from O(1) critical pairs, each three-point fibre contributes six such pairs, so there are p/6+O(1) triples and, by the total of p inputs, p/2+O(1) singletons. The finite-field moment is therefore
```
 (1/p)Σ_t r_t^k = (1+3^(k−1))/2 + O_k(1/p).
```
Apply ordinary Mertens or [Williams's mod-3 Mertens theorem](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf#page=1) to the resulting factors. The relative errors after removing the appropriate Mertens factors are O_k(p^(−2)), hence the residual products converge to positive constants.

The collision tilt also has an interpretation in terms of the centres. In the finite-prime model, weight each independent centre sector by its local collision moment and then normalize, and let Z_y count the sampled primes dividing the common centre. Its mean and variance are both
```
 ((1+3^(k−1))/2) log log y + O_(family,k)(1).
```
Indeed the posterior probability of the valuation-one sector is `(1/p²)Σ_t r_t^k+O_k(p^(−2))`. These Bernoulli coordinates remain independent under the finite product tilt; the variance changes from the mean by a bounded sum of squared probabilities. The standardized count is asymptotically standard normal by the bounded Bernoulli triangular-array criterion. The extra average centre factors are not a new assertion about *actual* integer witnesses or collision counts. The finite-prime model takes each local precision limit first and does not couple primes in a growing modulus to an integer asymptotic.

~~~js
for (const p of [7,11,13,19,31,43,61,97]) for (const A of [0,1,2,3]) {
 const r=Array(p).fill(0);
 for(let x=0;x<p;x++) r[(x*x*x+A*x)%p]++;
 const chi=a=>{a=(a%p+p)%p;if(!a)return 0;for(let x=1;x<p;x++)if(x*x%p===a)return 1;return -1};
 const inv3=(p*(p%3===1?2:1)+1)/3;
 const off=r.reduce((s,x)=>s+x*(x-1),0);
 const expect=A===0?(p%3===1?2*(p-1):0):p-chi(-3)-1-chi(-A*inv3);
 if(off!==expect)throw Error([p,A,"conic",off,expect]);
 const crit=new Set();
 for(let x=0;x<p;x++) if((3*x*x+A)%p===0)crit.add((x*x*x+A*x)%p);
 if(r.some((n,i)=>n===2&&!crit.has(i)))throw Error([p,A,"noncritical fibre"]);
 for(let k=2;k<6;k++){
  const base=r.reduce((s,x)=>s+x**k,0)/p;
  if(A===0){
   const expected=(1+(p-1)*(p%3===1?3:1)**(k-1))/p;
   if(Math.abs(base-expected)>1e-12)throw Error([p,A,k]);
  }
 }
}
~~~
