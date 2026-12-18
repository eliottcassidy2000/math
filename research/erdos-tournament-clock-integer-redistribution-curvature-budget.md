# Sharp curvature range for a fixed integer mass-transfer budget

Take the alternating closed-gap clock on 2k sites from the [curvature variance theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/91ba0d2c570458b079b57dea539f8f107355407a/concepts/rooted-cycle-observations/closed-dark-pole-sharp-trace-curvature.md). At all nonzero sites the mass is the same integer m≥2. The silent masses are positive integers with sum km. Let B be the total units added above m, equivalently the total units taken away. For

    1 ≤ B ≤ min(m−1, floor(k/2)),

the exact smallest and largest **scaled curvatures above the uniform value** are

    B(k−B)    and    B² floor(k²/4).

Here the scale is the one in the variance theorem: with coupling τ and pole λ₀, the actual excess in |T''(λ₀)| above its uniform value is the displayed number multiplied by 2m²λ₀²/τ⁴. No least-period constraint is imposed in the extremization.

The minimizing perturbations distribute unit transfers to isolated sites of the *cumulative* height word. Maximizing uses just one donor and one recipient an antipodal distance apart (the nearest possible distance if k is odd). Thus concentration in physical mass and concentration in cumulative height are different optimization rules.

## Lower bound: pay for every integer level

Let the circular integer word h have increments m−m_j over the silent sites. Its total variation is 2B. The variance theorem uses (λ₀/τ)h; before this factor, k² Var(h) is exactly the pair sum D=Σ_(i<j)(h_i−h_j)². Subtract an integer median of h. For each unit level crossed by h, split the circular sites at that height. Let s_t be the size of the smaller side. Below the median the lower side is the smaller, above it the upper side is the smaller, so Σ_t s_t=Σ_i |h_i|≥B by the triangle inequality on the increments. By integer spacing and counting pairs apart at each level,

    D ≥ Σ_(i<j)|h_i−h_j| = Σ_t s_t(k−s_t).

Choose integers 0≤r_t≤s_t summing to B, possible since Σ_t s_t≥B. The function f(u)=u(k−u) is strictly increasing on the integers from 0 to floor(k/2), and

    Σ_t f(r_t) = f(B)+2Σ_(t<u) r_t r_u ≥ f(B).

Equality forces only one occupied level and a minority of exactly B sites. Total variation 2B then says no two minority sites can be adjacent. Conversely any word on adjacent integer levels with an isolated minority of size B has both the prescribed budget and the stated minimum. The number of labeled minimizing mass words is twice the number of independent B-subsets of a k-cycle, namely 2k/(k−B) binom(k−B,B), if 2B<k. At 2B=k the complementary descriptions coincide and there are just the two alternating words. The independent-set formula follows by counting one mandatory majority site after each minority site and distributing the remaining k−2B majority sites among the B gaps, with k choices of starting site and B equivalent starting minorities.

## Upper bound: one interval

The range of h is at most B because either circular path between a minimum and maximum has variation at least their separation, while the total is 2B. With that range fixed the pair sum is strictly convex in each single coordinate, so the maximum over its coordinate box requires every coordinate at an endpoint. If n sites are at one end, the pair sum is n(k−n) times the squared range. The upper bound follows, and equality requires full range B and balanced counts. The budget then allows precisely two jumps, so the high sites form one interval, attaining the result. All the extremal jumps yield positive silent masses under B≤m−1.

At k=8 and B=3, the normalized excess is between 15 and 144. The smallest follows by three isolated unit pulses, the largest by moving all three units across four silent-site spacings. For B=1 the full possible values are d(k−d), d=1,…,floor(k/2), the same circular resistance kernel that appears in the [pair-jet reconstruction](https://github.com/eliottcassidy2000/math/blob/07a1fe2d3855f98964bc68638abd768f9602c4a5/research/tournament-clock-second-jet-recovers-marked-energy-circle.md).

## Exact replay

```js
for(let k=2;k<=8;k++)for(let B=1;B<=Math.floor(k/2);B++){
 let lo=Infinity,hi=-Infinity,nlo=0,nhi=0;
 const h=[];
 function go(i){
  if(i<k){for(let x=0;x<=B;x++){h.push(x);go(i+1);h.pop();}return;}
  if(!h.includes(0)||h.reduce((s,x,j)=>s+Math.abs(x-h[(j+1)%k]),0)!==2*B)return;
  const D=k*h.reduce((s,x)=>s+x*x,0)-h.reduce((s,x)=>s+x,0)**2;
  if(D<lo){lo=D;nlo=0;}if(D===lo)nlo++;
  if(D>hi){hi=D;nhi=0;}if(D===hi)nhi++;
 }
 go(0);
 const choose=(n,r)=>r===0?1:choose(n-1,r-1)*n/r;
 const count=2*B===k?2:2*k*choose(k-B,B)/(k-B);
 if(lo!==B*(k-B)||hi!==B*B*Math.floor(k*k/4)||Math.abs(count-nlo)>1e-9||nhi!==k*(k%2?2:1))throw Error([k,B]);
}
```
