# A tripled residue buys a second missing direction at an odd prime

The [sharp two-mark local split](https://github.com/eliottcassidy2000/math/blob/bbb660714deb3303899e12d92febc96363811608/research/roth_odd_prime_missing_residue_repair_three_or_four_entries_20261215.md) uses a prescribed sum and square sum. It can repair as many missing classes as there are occupied classes by doubling selected ones. At p≥5 a selected class can instead be **tripled**: eight available entries suffice to prescribe its first three moment residues while retaining three different marks. This gives a genuine second confluent direction, not two copies of its first derivative. The eight-entry bound is sufficient, not claimed sharp.

## An explicit eight-entry cubic seed

Center the three prescribed moments by the mean ℓ/8, which is defined at every odd p. It suffices to make a zero-sum tuple with any desired square and cube sums. Use
```
(x+1, x−1, −x, −x, u,−u,v,−v).
```
The cubic sum is 6x, so choose x accordingly. The square sum is 4x²+2+2(u²+v²); the last two squares can supply the entire residual over every odd finite field. The first four entries have three distinct values unless 2x=±1. In that exceptional case they have just two nonzero values that are not opposites (p≥5). Any opposite pair supplies a third: if the pair is zero it supplies zero, and otherwise a pair of opposites cannot lie in those two nonopposite classes. Reapply the original mean. This tests all 281,196 triples at primes 5 through 43 in the replay.

## Repair more holes than occupied classes

Consider the first p power sums at p≥5. Fix an occupancy on the mod-p residue classes. Choose orders m_s∈{1,2,3} at the occupied classes s, summing to p. Class s with m_s=2 must have the earlier uniform split budget (or pass the sharp local quadratic test); class s with m_s=3 must have eight entries available. This permits, for example, a distribution of orders 3 and 2 on just two occupied classes at p=5. All other positions may stay fixed.

Write values as s+ph. Normalize moments below p by dividing seed differences by p, and the top one by p². Write v_s=(1,2s,…,(p−1)s^(p−2),s^(p−1)) and S_{s,j}=Σh^j in class s. The residue edits through the third normalized digit are
```
Σ_s [v_s S_{s,1} + p v'_s S_{s,2}/2 + p² v''_s S_{s,3}/6] mod p³.
```
This is direct binomial expansion. The monomial of pure degree p in the top coordinate has normalized p-factor p^(p−2), so it contributes nothing mod p³ when p≥5. The column families v_s for all occupied classes, v'_s for classes of order at least two, and v''_s for classes of order three form a confluent basis: the transpose evaluates polynomials of degree <p with the indicated multiplicities, and multiplicities total p.

At the first digit, the target must lie in the occupied linear span. This fixes all S_{s,1} mod p. For order-one classes pick a single variable, with h-residue equal to its class sum and other entries with h=0. At the second digit subtract the known squares from those classes and the chosen mean lifts. The remaining target must lie in the span of v_s and allowed v'_s; this fixes square residues where they can move and next mean digits. These are compatibility tests for this chart, not a criterion ruling out every other occupancy. Choose doubles with the requested quadratic read. At the third digit freeze their resulting cubic residues, and the known cubic residues of singles. Solve in the whole confluent basis to set the cubic read in every triple, the next adjustable square digits and the next mean digits. The eight-entry seed allows *every* resulting prescribed triple. Its three marked h-values have a unit moment Jacobian (6 times the Vandermonde). The two-entry moment Jacobian on the chosen distinct double marks is a unit as well. These local charts let us choose the exact required mean and square lifts without changing the already prescribed cubic residue.

For the final lift use local moment coordinates in each marked class: mean, square sum, cube sum up to order m_s. Shift these coordinates by p³, p², p respectively, keeping the other local coordinates exactly fixed. The normalized output change divided by p³ has derivative columns v_s, v'_s/2, v''_s/6 and is linear modulo p. Indeed the terms omitted from the binomial expansion are in p³ times a polynomial whose change is p-divisible because the underlying marks do not change mod p in h. Ordinary unit-Jacobian lifting then fits the exact remaining target. Holding the quadratic read exactly fixed in the third direction matters: just moving three raw h-values in a linear kernel can leave a second-order error at this precision.

The [refine-before-lifting atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/d474e72d4dca6d700c4efec197ec1cf006b93ba4/abstract-concepts/refine-an-unsplit-residue-before-lifting.md) and [marked Hermite translation](https://github.com/eliottcassidy2000/translations/blob/9c4e9c73211b85a1acdc8a00aaa31c17f53b47d5/absolute-shtuka/heraclitus_split_budget_to_hermite_puncture_20261215.md) apply at this extra multiplicity. Fixed signs change the residue seed supply, as in the [signed fourth-read width](https://github.com/eliottcassidy2000/math/blob/a6a143144dbdc91f9ef43e5ffe85b9f19d5fc933/research/roth-signed-fourth-dyadic-moment-mod32-sharp-nineteen.md); this proof uses unsigned supply and does not transfer those signed thresholds. No conclusion about unrestricted p² width, legal Roth slots, or a common lattice across primes.

```js
let checks=0;
for(const p of [5,7,11,13,17,19,23,29,31,37,41,43]){
 const mod=x=>(x%p+p)%p, inv=x=>Array.from({length:p},(_,i)=>i).find(i=>mod(i*x)===1),h2=inv(2),h6=inv(6),h8=inv(8), lookup=new Map();
 for(let u=0;u<p;u++)for(let v=0;v<p;v++)lookup.set(mod(u*u+v*v),[u,v]);
 for(let L=0;L<p;L++)for(let Q=0;Q<p;Q++)for(let U=0;U<p;U++){
   const a=mod(L*h8), qp=mod(Q-8*a*a), up=mod(U-3*a*Q+16*a*a*a), x=mod(up*h6);
   const [u,v]=lookup.get(mod((qp-4*x*x-2)*h2));
   const h=[x+1,x-1,-x,-x,u,-u,v,-v].map(z=>mod(z+a));
   if(new Set(h).size<3||[1,2,3].some((j,i)=>mod(h.reduce((s,z)=>s+z**j,0))!==[L,Q,U][i]))throw Error(JSON.stringify({p,L,Q,U,h}));
   checks++;
 }
}
console.log(checks);
```
