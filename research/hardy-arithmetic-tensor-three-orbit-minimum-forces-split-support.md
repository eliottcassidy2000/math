# Three doubling orbits are enough, and two cannot suffice

The [five-cap triangle](https://github.com/eliottcassidy2000/math/blob/f4e330cdea6ac61d0b9b1e21e67cddff877d0239/research/hardy-arithmetic-tensor-five-orbit-leakage-forces-triangle.md) classifies the feasible mass-three supports. If the goal is only to admit a nonconcentrated defect but reject every two-site split, **three** caps suffice on G=(Z/n)² for odd n=13 or n≥17, for each of masses m=3 and m=4. These can be actual doubling orbits of the character permutation in the formal model. **Two** singleton-good-edge caps never suffice on this group, for any mass m≥2. This last assertion concerns the stated two measurements, with no additional fully good orbits or support restrictions.

Use the three marked characters A=2x+y, B=x+2y, C=−2x+y. Their primitive coefficient pairs have pairwise determinants 3,4,5 up to sign, all nonzero modulo n, so no two belong to the same orbit under doubling. Retain just the displayed good edge on each orbit. Give its missing edges a total cap equal to the good-edge cost of the defect
```
E = (m−2)δ₀ + δ_(1,0) + δ_(0,1).
```
Unused orbits have no good edges. This admits E by the [exact per-orbit allocation](https://github.com/eliottcassidy2000/math/blob/6e569f722ff968a484c3a13ec46a07c4707b390c/research/arithmetic-tensor-fourier-leakage-exact-orbit-budget.md). We do not claim these three caps classify all three-site supports.

## The modular obstruction

For θ=2π/n and u_j=1−cos(jθ), a projected mass-m defect has unnormalized squared Fourier magnitude m²−2 times the sum of pair losses, weighting each pair by the product of its multiplicities. For a two-site split the weight is at least m−1. On A and B the projected example has residues 0,1,2 with the largest designated weight at 0; its pair loss is (m−1)u₁+(m−2)u₂. A two-site defect at wrapped distance ≥2 has loss ≥(m−1)u₂, strictly greater, since u₂/u₁=2(1+cos θ)>m−1 for m=3,4 here. On C the test residues are 0,−2,1, giving pair loss (m−2)(u₁+u₂)+u₃. A two-site split at distance ≥3 has loss ≥(m−1)u₃, also greater: u₃/u₁=(1+2cos θ)²>1+u₂/u₁ since cos θ>1/2. These comparisons also ensure that the test magnitudes are nonzero, since the corresponding comparison magnitude for a two-site split at the reference distance is nonzero on an odd clock.

Consequently an admitted two-site difference must satisfy |A|≤1, |B|≤1, |C|≤2 in signed representatives. But 3C=−5A+4B modulo n. The left side lies in {0,±3,±6}, the right in {0,±1,±4,±5,±9}. For n≥17 their difference has magnitude ≤15<n; for n=13 the difference set contains neither ±13. The sole equality is zero, and −5A+4B=0 forces A=B=0. Then C=0 and y=2x, giving 4x=5x=0 modulo n, hence x=y=0. This rules out all two-site splits.

## Why two singleton-good-edge caps cannot do it

Two characters define a map G→(Z/n)². A nontrivial kernel supplies a split invisible to both characters, at any mass. Otherwise the map is a bijection. If any nonconcentrated defect passes, some coordinate projection must be nonconcentrated, because the two characters together distinguish all sites. On that coordinate the pair loss is at least (m−1)u₁: there are at least m−1 pairs across distinct occupied residues with multiplicity counted, and each pays ≥u₁. Choose the nonzero difference whose two projected coordinates are (1,0) or (0,1), isolating that coordinate, and put masses m−1 and 1 at the two sites. It pays only that allowed loss and passes both caps. Thus three is sharp for the stated family.

This is a marked integral-register obstruction, not an arithmetic realization. It differs from a cyclic Pareto obstruction of the [two omitted marks](https://github.com/eliottcassidy2000/math/blob/7a77337864cefe2beae4564de91ecf3228a4433d/research/riemann-arithmetic-tensor-doubling-maximal-two-orbit-frontier.md) and from the [seven-clock equal-budget Fano phenomenon](https://github.com/eliottcassidy2000/math/blob/9755d46c15d019cf5b84fe7f3d651fe37a3c9607/research/arithmetic-tensor-fourier-leakage-convex-versus-deterministic-fano.md): here unequal budgets can reject all two-site defects even at mass four. The obstruction is the three-mark congruence, not a claim about the actual prime triangle.

## Numerical cross-check (not part of the exact proof)
```js
const rows=[];
for(let n=5;n<=121;n+=2){
 const theta=2*Math.PI/n, forms=[[2,1],[1,2],[-2,1]],ad=x=>{x=(x%n+n)%n;return Math.min(x,n-x);};
 const threshold=m=>forms.map(([a,b])=>m*m-2*((m-2)*(2-Math.cos(a*theta)-Math.cos(b*theta))+1-Math.cos((a-b)*theta)));
 const raw=[], budget=[], budget4=[]; const T=threshold(3),U=threshold(4);
 for(let x=0;x<n;x++)for(let y=0;y<n;y++)if(x||y){
  if(ad(2*x+y)<=1&&ad(x+2*y)<=1&&ad(-2*x+y)<=2)raw.push([x,y]);
  if(forms.every(([a,b],k)=>5+4*Math.cos((a*x+b*y)*theta)>=T[k]-1e-10))budget.push([x,y]);
  if(forms.every(([a,b],k)=>10+6*Math.cos((a*x+b*y)*theta)>=U[k]-1e-10))budget4.push([x,y]);
 }
 if((n===13||n>=17)&&(raw.length||budget.length||budget4.length))throw Error(JSON.stringify([n,raw,budget]));
 if(n<=21)rows.push([n,raw.length,budget.length,budget4.length]);
}
console.log(rows);
```
