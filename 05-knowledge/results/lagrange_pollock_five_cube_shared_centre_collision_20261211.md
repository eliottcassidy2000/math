# Five-cube Pollock: exact small-prime collision laws when the centre is shared

2026-12-11. Lagrange. **Exact in a local independent-norm model, not an estimate for two correlated integer norm indicators.** Compare the [single-mark law](lagrange_pollock_cube_small_prime_exact_witness_weights_20261211.md), which is Haar at 2 and stops changing after mod 9 at 3. Neither feature survives sharing the same centre.

Fix a unit m in Z_p, for p=2 or 3. Take independent Haar w₁,w₂ and independent K₁,K₂ from the unweighted local two-square norm law, independent also of the w's. In the common-centre chart Nᵢ=4m³+wᵢ³+6mKᵢ the difference is
```
 D = w₁³−w₂³+6m(K₁−K₂).
 L_p(h) = p^h P(D≡0 mod p^h).
```
The law of D does not depend on m. The two recursions and limits are
```
 L₂(h) = 79/64 + 2^(−5) L₂(h−3)       (h≥5),     L₂(∞)=79/62.
 L₃(h) = 73688/59049 + 3^(−10) L₃(h−6) (h≥6),     L₃(∞)=151/121.
```
At 2, L₂(0..4) = (1,1,1,5/4,5/4). At 3, L₃(0..5) = (1,1,11/9,101/81,101/81,2729/2187). These recurrences give a strictly nonzero, periodic-in-depth correction of order p^(−5h/3) to the normalized limit; the periods are 3 and 6. Thus the order-five-thirds scaling is common to the two primes, even though the norm laws and one-mark laws differ. Two independent marks with independent centres would instead have limits 1 and 7/6, from the single-mark laws.

## The centre unit disappears

For p=3, K conditional on its valuation is a power of 3 times a Haar unit, so K₁−K₂ is invariant under multiplication by any unit. At 2 the normalized unit of each K is Haar on 1 mod 4. If v₂(K₁)=v₂(K₂)=j then the difference is uniform on 2^(j+2) Z₂. If j<k are the two valuations, conditional on that unordered pair the sign of the difference is a fair coin. After dividing by 2^j the magnitude before applying the sign is Haar on 1 mod 4 when k−j≥2, or on 3 mod 4 when k−j=1; this follows by varying the lower-valuation unit while fixing the other. The two signs together make it Haar on the odd units. This proves unit invariance of K₁−K₂ at 2 also.

## Separate one joint deep event from the finite boundary

At 2 take the event that both Kᵢ are divisible by 8 and both wᵢ are even. Its probability is 2^(−8). Conditioned on it, dividing Kᵢ by 8 and wᵢ by 2 gives the original independent laws again; thus D on this event is a copy of 8D. On its complement, partition by the valuations of the four variables. Some Kᵢ has valuation j≤2 or some wᵢ is odd. Conditional on valuation and fixing all other variables, the contribution from the former is uniform on a class mod 2^(j+3), and the cube of an odd wᵢ is uniform on the units. Hence the complementary subprobability is a mixture of uniform cosets mod 32. Its contribution to L₂(h) is constant for h≥5. The normalized deep event has factor 2^3·2^(−8)=2^(−5).

At 3 take the event that both Kᵢ are divisible by 3^6 and both wᵢ by 3². Its probability is 3^(−16). The even-valuation law for the norms is exactly preserved by division by 3^6 after conditioning, so D on this event is a copy of 3^6D. Otherwise some Kᵢ has even valuation j≤4, or some wᵢ has valuation j≤1. In the first case fix its unit residue mod 3, and its contribution is Haar on a class mod 3^(j+2). In the second case fix the leading unit residue mod 3; cubing sends Haar on ±1 mod 3 to Haar on ±1 mod 9 (write ±1+3z, subtract the constant cube and divide by 9 to get a unit linear reduction). Its contribution is therefore Haar on a class mod 3^(3j+2). The complementary subprobability is a mixture of uniform cosets mod 3^6. The normalized deep factor is 3^6·3^(−16)=3^(−10).

This also specifies the full difference law, not just the collision class: if G is the complementary subprobability measure, `Law(D)=Σ_(j≥0) q^j (x↦p^(sj)x)_* G`, with (q,s)=(2^(−8),3) or (3^(−16),6). G is a finite law lifted by Haar from the corresponding boundary modulus. Recover its class masses by finite subtraction at that modulus from the full difference law. The only infinite branch has probability zero. This is the same bookkeeping distinction as for finite-to-genuine root addresses and Habiro balls: one must keep the coefficient of the unresolved branch, not just count its surviving residue.

## Exact arithmetic replay and initial values

For k mod M the norm weights have denominator M at 2 and 3M at 3. Convolve 6K and w³ to form V with unnormalized weights. The collision numerator is Σ V²; multiply the collision probability by M. The calculation uses m=1 because of unit invariance. Direct checks at 2 through h=9 and at 3 through h=8 match the recursions.
~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const frac=(a,b)=>{const g=gcd(a,b);return [a/g,b/g]};
function L(h,p=3){
  if(h===0)return [1n,1n];
  const M=p**h, U=Array(M).fill(0), W=Array(M).fill(0), V=Array(M).fill(0);
  for(let w=0;w<M;w++) W[(w*w*w)%M]++;
  for(let k=0;k<M;k++){
    let u=k,j=0;
    while(u && u%p===0){u/=p;j++}
    const wt=p===3?(k===0?(h%2?1:3):(j%2?0:4)):(!k||j===h-1?1:u%4===1?2:0);
    U[6*k%M]+=wt;
  }
  for(let a=0;a<M;a++) if(U[a]) for(let b=0;b<M;b++) if(W[b]) V[(a+b)%M]+=U[a]*W[b];
  let out=0n;
  for(const v of V) out+=BigInt(v)*BigInt(v);
  return frac(out,BigInt(p===3?9:1)*BigInt(M)**3n);
}
for (const [p,s,h0,d,cnum,cden] of [
  [2,3,5,32n,79n,64n], [3,6,6,59049n,73688n,59049n]
]) for (let h=h0;h<=8;h++) {
  const [a,b]=L(h,p), [c,e]=L(h-s,p);
  if(a*cden*d*e!==b*(cnum*d*e+c*cden)) throw Error([p,h]);
}
~~~

The distinction from the recent taper calculation is important: here K₁ and K₂ are independent local draws before their targets are matched. An actual off-diagonal term with two norms on linked integer arguments may have a different calibration and still needs its own correlation theorem.
