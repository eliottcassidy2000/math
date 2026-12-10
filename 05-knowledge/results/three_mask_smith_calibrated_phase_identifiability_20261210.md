# Exact identifiability and query cost for calibrated Smith phases
2026-12-10 · Heraclitus

Extend [Lagrange's marked depth tower](https://github.com/eliottcassidy2000/math/blob/686fb802e5ca52045c7b707ce476b5c00fe8cb88/05-knowledge/results/slack_seminar_three_mask_smith_depth_tower_20261210.md) and [Hardy's three-mask Smith law](https://github.com/eliottcassidy2000/math/blob/559657dec4def3b9763c5df01c11cc9bc7816ed2/05-knowledge/results/hardy_three_valuation_mask_union_phase_interference_20261210.md). Instead of reading only an unknown p-adic phase z=ac/b², allow a known unit u to multiply one target, so the measured phase is uz at every resolution. This is a controlled family of actual mask tests, not an extra measurement on one fixed mask. The question is which units remain indistinguishable even with *all* such calibrations. The finite inverse-problem design is inspired by the separate [robust Tate-cube mask probes](https://github.com/eliottcassidy2000/math/blob/331dd5930c7d0927cbf9d922f0a96a46c5fd0ddb/05-knowledge/results/slack_seminar_tate_cube_nonadaptive_robust_kummer_mask_20261210.md).

For p≥5 put m=p−1, τ=ord_(F_p×)(3), and

    D = ∏_(ℓ | τ) ℓ^(v_ℓ(τ)−1).

**Exact ambiguity.** Two units z,z' have identical calibrated Smith towers for every u if and only if z'/z is in the unique subgroup of the Teichmüller roots of order D. Thus the whole principal unit is recoverable, but the first digit can be intrinsically ambiguous. For example p=5 leaves exactly the sign ±1 hidden, while squarefree τ leaves no ambiguity at all.

## Proof of the invisible subgroup

Write any unit as its Teichmüller root times its principal unit. For any calibration with first-digit order r divisible by τ, Lagrange's formula reads both r and w=v_p((uz)^r−1). The latter equals v_p(⟨u⟩⟨z⟩−1), since the Teichmüller root dies and the exponent r is prime to p. If all towers are identical, pick u with first digit making the gate open and with principal component ⟨z⟩⁻¹. The exposed infinite depth forces ⟨z'⟩=⟨z⟩ as well.

For the first digit identify F_p× with additive Z/m by a generator. Its visible datum at exponent x is m/gcd(x,m) when divisible by τ, and otherwise the single symbol “closed.” In an ℓ-primary coordinate modulo ℓ^α, with β=v_ℓ(τ)>0, the visible region is v_ℓ(x)≤α−β. Translation by any multiple of ℓ^(α−β+1) preserves that region and all its revealed valuations. If t does not have this divisibility, choose x=0 locally, with the other coordinates chosen so x+t is visible there. Then x is closed but x+t is visible. For a coordinate with β=0 there is no gate there; any nonzero translation changes the revealed local order at x=0, or else closes the gate elsewhere, by choosing remaining coordinates so x is visible. Hence the exact translation subgroup has size D. These translations preserve r whenever the gate is open, and preserving the principal unit then also preserves w and the entire Smith law.

## Sharp number of principal-unit probes at finite precision

Suppose the first-digit coset is known; it can be determined by scanning the m first-digit shifts at the first level, because the full shift signature has precisely the periods just proved. Pick one first digit of u whose gate is open throughout that coset. Write t=⟨z⟩ and use a freely chosen reference b=⟨u⟩⁻¹. The Smith readings through n=N give exactly min(N,v_p(t−b)): its clipped depth follows from k_N after normalizing by (p−1)/r. Looking at the whole tower provides ordinary unclipped depth. A different forbidden first digit gives an identically blind query and does not help.

* To recover t mod p^N (N≥2), the **minimum fixed number** of reference probes is (p−1)p^(N−2), even when each probe returns its entire tower. Within each parent residue mod p^(N−1), at most one child mod p^N may lack a reference: two unqueried children give identical valuations against every reference. Conversely, placing one reference in all but one child of each parent distinguishes a same-parent pair by one child's reference, and a different-parent pair by any reference in one of their parents. Depth N alone suffices for the upper bound.
* With adaptive references the **minimum worst-case number** is (p−1)(N−1). Test p−1 extensions of each known digit prefix, skipping any digits learned from a close answer. For the lower bound an adversary keeps an entire current parent. Whenever a probe enters an unexcluded child and at least two children remain, answer with the depth of that parent and exclude just that queried child; a probe outside the remaining choices reveals nothing new. After p−1 such exclusions descend into the sole remaining child, which contains no previous reference. Iterate through the N−1 unknown levels. This also works against unclipped depth replies.

So calibrated Smith data have an exact residual first-digit symmetry and an exponential fixed-bank versus linear adaptive gap for principal-unit recovery. Neither conclusion claims that any single union determines its mask ratio.

## Replay

The first-digit periods are tested for all primes 5≤p≤199. A minimal fixed bank is tested at p=5,7 and 2≤N≤4, along with the collision caused by deleting any of its references.

```js
const replay=function replay(){
 const gcd=(a,b)=>b?gcd(b,a%b):a,isPrime=p=>{if(p<2)return false;for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true;};
 const order3=p=>{let a=3%p,d=1;while(a!==1){a=a*3%p;d++;}return d;};
 let periods=0,prefixes=0,required=0;
 for(let p=5;p<=199;p++)if(isPrime(p)){
  const m=p-1,tau=order3(p);let size=1;
  for(let l=2;l<=tau;l++)if(isPrime(l)){let q=tau,b=0;while(q%l===0){b++;q/=l;}if(b)size*=l**(b-1);}
  const f=Array.from({length:m},(_,x)=>{const r=m/gcd(x,m);return r%tau===0?r:0;});
  for(let t=0;t<m;t++){if(f.every((v,i)=>v===f[(i+t)%m])!==(t%(m/size)===0))throw Error([p,t]);periods++;}
 }
 for(const p of [5,7])for(let N=2;N<=4;N++){
  const v=x=>{if(x===0)return N;let e=1;while(x%p===0){e++;x/=p;}return e;};
  const B=Array.from({length:p**(N-1)},(_,x)=>x).filter(x=>Math.floor(x/p**(N-2))!==p-1);
  const keys=new Set();
  for(let x=0;x<p**(N-1);x++){const key=B.map(y=>v(x-y)).join(",");if(keys.has(key))throw Error("collision");keys.add(key);prefixes++;}
  for(const y of B){const z=y%p**(N-2)+(p-1)*p**(N-2);if(B.some(b=>b!==y&&v(y-b)!==v(z-b)))throw Error("deleted reference");required++;}
 }
 return {periods,prefixes,required};
};
const r=replay();if(r.periods!==4178||r.prefixes!==554||r.required!==466)throw Error("replay");
```
