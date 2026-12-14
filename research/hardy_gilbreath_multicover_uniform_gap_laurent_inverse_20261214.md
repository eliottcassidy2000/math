# Ordinary Laurent inversion makes a nonsaturating wheel gap quantitative

Start with the [cyclotomic saturation criterion](https://github.com/eliottcassidy2000/math/blob/cd6805b9742d2f1778af9071f5cd1ef5f9eb2d7d/05-knowledge/results/kaczynski_gilbreath_noise_multiplicity_cyclotomic_saturation_20261214.md) and the [inverse-motif read dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/two-contact-inverse-motif-covering-and-pair-repair.md). Here b(z)=Σ_(a∈S)z^a is the **ordinary** motif polynomial, h=|S|, and θ_m is the minimum asymptotic raw integer density of an m-fold translate cover. The minimum can be read on a periodic core by the finite-state cover model. All bounds below are on that stencil model, not prime contacts.

Suppose b has no zero on the complex unit circle. Its Laurent inverse g=1/b is analytic on an annulus around that circle, so G=Σ_j |g_j| is finite. Set φ to the fractional part of m/h. If φ≠0 then
```
θ_m − m/h ≥ 2φ(1−φ)/(hG−1+2φ).
```
In particular the absolute excess is bounded away from zero uniformly along each nonintegral residue class as m grows. A root-of-unity test alone does not prove this quantitative bound for motifs with other unit-circle roots.

**Proof.** For a periodic integer multicover x, put s=b*x−m≥0, y=x−m/h, and δ=mean(x)−m/h. Then y=g*s and mean(s)=hδ. Averaging over the period and using the triangle inequality gives mean|y|≤Ghδ. On the other hand for every integer j, |j−φ|≥φ+(1−2φ)j (the chord through j=0,1, continued outside that interval). Take j=x−floor(m/h); its average is φ+δ. Thus mean|y|≥2φ(1−φ)+(1−2φ)δ, proving the formula. Either convolution convention gives the same inverse norm by reflection. The denominator is positive, since hG≥1 from evaluating the inverse at one.

The bound is independently certifiable without resolving complex roots. For any finite rational Laurent polynomial a with ||1−ab||₁<1, the absolutely convergent geometric series gives G≤||a||₁/(1−||1−ab||₁). For S={0,1,3}, the following integer certificate (scale 10,000; start exponent −14) has numerator norm 29828 and residual numerator norm 292. Thus G≤7457/(3·809) and
```
m≡1 mod 3:   θ_m−m/3 ≥ 1618/32343;
m≡2 mod 3:   θ_m−m/3 ≥ 809/17385.
```
Adding the constant-one cover proves that the excess is nonincreasing along each class mod h. These lower bounds therefore also apply to its limiting excess in those two classes, without identifying either optimum.

```js
const coeff=[-29,42,-62,91,-134,196,-287,421,-617,904,-1325,1943,-2847,4172,3885,-1038,-3134,-751,1789,1345,-594,-1195,-151,745,450,-299,-446,-4,303,143,-140,-163,20,120,43];
let sum=0,res=0;
for(let j=0;j<coeff.length+3;j++){
 const bj=[0,1,3].reduce((x,k)=>x+(coeff[j-k]||0),0);
 res+=Math.abs((j===14?10000:0)-bj);
 sum+=Math.abs(coeff[j]||0);
}
if(sum!==29828||res!==292)throw Error('inverse certificate');
console.log({sum,res});
```

**Fixed-period refinement, distinct from global optimization.** On any prescribed cyclic period T with circulant C, let e(r) be the least sum of entries of a nonnegative integer slack vector s such that r·1+s lies in the integer image of C. Here r is a residue mod h, and a candidate always exists by padding every slack coordinate to h−r when 0<r<h. For all sufficiently large m in that class, the optimal density **on that fixed period** is exactly m/h+e(r)/(hT). The lower bound uses the image condition for any actual cover; for the upper bound solve the signed integer equation for a minimizing slack at m=r, then add copies of the constant vector until all marks are nonnegative. This computes eventual overhead by integer image congruences but does not constrain the period of a globally optimal nonsaturating cover.
