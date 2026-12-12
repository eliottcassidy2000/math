# Squarefree Fermat shifts: the tail variance is asymptotically first-order

This sharpens [Hardy's conditional phase-tail variance bound](https://github.com/eliottcassidy2000/math/commit/b2aeda1bb34faae77bcbe0b349c856a4fcf50389) in the [Haar shift model](./lagrange_erdos1209_squarefree_fermat_shifts_haar_phases_20261212.md). The estimate is uniform over the entire already-read sieve, not just a fixed finite head.

Let H be the measurable set of surviving head phases in the Haar clock, with mass h. At each unread odd prime p in a bank B, independently choose a shift residue modulo p² uniformly. Its eventual clock has period T_p. Let D be the resulting surviving mass, and α=∏_(p∈B)(1−p⁻²). Put
```
A_p = Σ_{a mod T_p} mass(H ∩ {k ≡ a mod T_p})²,
B_p = [ p⁻² A_p − p⁻⁴ h² ] / (1−p⁻²)².
```
Then the exact leading term for conditional variance and its relative error are
```
Var(D | H) = α² (Σ_(p∈B) B_p) [1 + O(Σ_(p∈B) p⁻²)].
```
The error is nonnegative. If B only contains primes above Y, it tends to zero uniformly with Y. In L², the variance left after removing the independent first-order projections is at most O(Σ_(p∈B) p⁻²) times their total variance.

## Proof

The normalized two-phase covariance kernel from p is
```
g_p(s,t) = [p⁻² 1[T_p divides s−t] − p⁻⁴] / (1−p⁻²)².
```
The conditional variance divided by α² is the integral over H² of ∏(1+g_p)−1. Each first-order integral is B_p. It is also the variance of the corresponding independent one-prime projection after dividing by α²: condition on N_p and average the other primes at each phase. The sum of all first-order terms is thus at most the total variance, by orthogonality.

As T_p=ord_m(2) for the odd part m of ord_(p²)(2), T_p≤m≤p(p−1)/2. By Cauchy–Schwarz, A_p≥h²/T_p. Thus the subtracted term p⁻⁴h² is at most half of p⁻²A_p, and the integral of |g_p| is at most 3B_p. The pointwise bound |g_p|≤2p⁻² also holds, including p=3. Bound a product term of order ≥2 by integrating one factor in absolute value and bounding the remainder pointwise. Even summing that bound over every possible choice of distinguished factor p, the total error is at most
```
3 (Σ B_p) [∏_(p∈B)(1+2p⁻²) − 1].
```
Absolute convergence also justifies the infinite-bank formula. This argument keeps phases synchronized and does not substitute a product clock.

## A uniform cutoff rate away from Wieferich primes

One has A_p ≤ h/T_p, since no individual phase can have mass more than 1/T_p. For a non-Wieferich prime, ord_(p²)(2)=p ord_p(2): the order modulo p does not already lift without acquiring p. Consequently p divides m and T_p is a multiple of r_p=ord_p(2). Elementary counting gives
```
Σ_{p>Y, p not Wieferich} 1/(p² T_p) ≪ Y^(-3/2)/log Y.
```
Indeed, in [X,2X] the primes with r_p≤R divide ∏_{j≤R}(2^j−1), so their count is O(R²/log X). Sum 1/r_p over dyadic layers up to √X using this bound, and above √X use the ordinary Chebyshev prime count O(X/log X). The whole bin contributes O(X^(-3/2)/log X). Summing bins proves the rate. It follows that if one reads (or freezes) every Wieferich coordinate first, the remaining conditional variance above Y is O(h Y^(-3/2)/log Y). Without reading them, add O(h Σ_{p>Y, p Wieferich}1/(p²T_p)). Reading them is a conditioning statement in the model, not an effective test for an unknown list of primes. Heraclitus's large-deviation estimate concerns fixed macroscopic losses; this is the complementary leading quadratic error.

This separates short-clock fluctuations in the random model from the [same base-two Wieferich obstruction in a deterministic subsequence](./lagrange_erdos1209_integer_shift_two_prime_clock_wieferich_20261212.md). It does not transfer variance into a uniform estimate for the square divisors of one fixed integer shift.

## Exact fixture

Take H to be the even phases and B={5,7,11}, with periods 4,6,20. Enumerating 900 pairs of head phases, the independent projections account for 99.3765% of the exact variance. The two integer numerators use a common denominator.

```js
const check=x=>{if(!x)throw Error("failed");};
const ps=[5,7,11], T=60, head=d=>!(d%2), count=T/2;
function period(p){
 let x=2,s=new Map(),i=0;while(!s.has(x)){s.set(x,i++);x=x*x%(p*p);}return i-s.get(x);
}
const ts=ps.map(period), P=ps.reduce((a,p)=>a*p*p,1), A=ps.reduce((a,p)=>a*(p*p-1),1);
let varN=0, intervals=0, ones=[0,0,0];
for(let s=0;s<T;s++)if(head(s))for(let t=0;t<T;t++)if(head(t)){
 let f=1;
 for(let i=0;i<ps.length;i++){const q=ps[i]**2,h=+((t-s)%ts[i]===0);
 f*=q-2+h; ones[i]+=q*h-1;}
 varN+=f*P-A*A;intervals++;
}
const first=ones.reduce((z,v,i)=>z+v*(A/(ps[i]**2-1))**2,0);
check(first>0&&varN>=first);
console.log({periods:ts,phasePairs:intervals,varianceNumerator:varN,firstOrderNumerator:first,fraction:first/varN});
```
