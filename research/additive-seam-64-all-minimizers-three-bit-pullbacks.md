# Every optimal 64-row additive seam is a three-bit pullback

Independent equality work: [Hadamard’s optimal-mask rigidity](https://github.com/eliottcassidy2000/math/blob/aaffb30873fb7a965554e4e2f2fcf68eab06b86f/research/additive_seam_exact_64_optimal_mask_rigidity.md) and [Gauss’s classification and common-translation join](https://github.com/eliottcassidy2000/math/blob/881903fd3bc00ac8b387f112e6ceff4394d41359/research/a203069_wheel_density_and_exact_dyadic_resets_20261213/EQUALITY64.md). The present proof gives the tight affine-word calculation, raw gauge count and the elliptic obstruction for inverse/trace at other field sizes.

**Theorem.** In the arbitrary-covector six-dimensional binary model of the [sharp 224 theorem](https://github.com/eliottcassidy2000/math/blob/c7794eb18faa408b5916a983f2a584f21e92742c/research/additive-seam-64-exact-224-direction-pair-quotient.md), every optimal bad mask consists exactly of the eight affine cosets of a common three-dimensional subspace, with every within-coset pair and no other pair bad. There are **1,395 masks** on the named addresses and **2,925,527,040 minimizing covector assignments**. Each assignment equals a finite-field inversion/trace pullback up to a common covector and an alternating bilinear form.

## Normalize one half

The sharp theorem gives an optimal 32-point half H; translate it to a linear hyperplane. Write the other half as H+e. The [exact 32-row equality classification](https://github.com/eliottcassidy2000/math/blob/e86efc075bf0baf25fd99fe6b3d8b3d8bef7c111/05-knowledge/results/additive-seam-unrestricted-sharp-error-thirty-two-rows.md) makes the bad blocks in H the eight fibers F_a of a linear map ρ:H→F₂³. Use the standard three-bit reference L depending only on ρ and subtract an invisible correction so that f(y)|_H=L_y for y∈H. Such a correction extends to the full space: extend a common covector and extend the alternating form by zero on e. Let b(y)=f(y)(e) on H.

For a row x=z+e write a=ρ(z). The [join formula](https://github.com/eliottcassidy2000/math/blob/94ea61d69056a21195ae0c7bdd45b4941b417a42/research/additive_seam_rigid_hyperplane_cross_cost.md) says its cross-error word, indexed by y∈H, is
`b + δ_a + A_x,`
where δ_a is the indicator of F_a and A_x is an affine binary word on H. The linear coefficient of A_x is exactly f(x)|_H−L_z: pairing the covector deviation with z+y gives this coefficient, with everything else constant in y. All eight values a occur four times in H+e.

Let d_a be the distance from b+δ_a to the affine words. For a≠a', the sum δ_a+δ_a' has weight eight, and every nonconstant affine word has weight sixteen, so the distance of this sum to the affine words is eight. The triangle inequality gives d_a+d_a'≥8. The 128 cross-errors at equality therefore force each d_a=4 and every cross row to use a nearest affine word: sum the 28 inequalities to get ∑d_a≥32, then all inequalities and all row bounds must be equalities.

## Equality in the affine distance calculation

Choose one row x₀ with index a₀. Replace b by b+A_(x₀) and every A_x by A_x+A_(x₀); this is merely a change of variables in the cross words. Now b has weight at most eight, as b+δ_(a₀) has weight four.

If |b|<8, every b+δ_a has weight at most eleven and no nonzero affine word can be within distance four (its weight is at least sixteen). Thus all A_x=0, and |b∩F_a|=|b|/2 for every a. Sum this identity over a to obtain b=0. In this case every cross-error word is δ_a.

If |b|=8, a touched fiber intersects b and makes b+δ_a have weight below twelve; again A_x=0 is forced, giving |b∩F_a|=4. Thus b is exactly the union of two full fibers F_u,F_v. For an untouched a the word b+δ_a has weight twelve, and achieving distance four forces A_x to be the indicator of a weight-sixteen affine hyperplane containing all three full fibers F_u,F_v,F_a. Any affine hyperplane containing an entire fiber annihilates ker ρ in its linear coefficient. It is therefore a union of four ρ-fibers, and the three images determine its unique affine plane. The fourth label is u+v+a. For the touched fibers the error word is the other touched fiber. Consequently in all cases a single c∈F₂³ gives the cross-error word δ_(a+c); the closest affine word A_x is unique and depends only on a. The value c is zero in the first case and u+v in the second.

## Glue and count

Because A_x depends only on a (this survives undoing the common affine reparametrization), f(x)|_H depends only on a. Within H+e, all pairs with the same a are thus bad. They account for exactly 48 errors, the whole optimum in that half. Gluing the partitions with the shift c shows that the full bad mask is equality of the rank-three linear read
`Π(z+s e)=ρ(z)+s c.`
There are no other bad comparisons.

Conversely every rank-three linear partition is achieved by choosing an identification of the quotient with F₈ and pulling back inversion and the binary trace, as in the sharp theorem. A partition is determined by its kernel, and there are [6 choose 3]_2=(63·62·60)/(7·6·4)=1,395 three-spaces. For a fixed mask the difference between any two maps is comparison-invisible. Subtracting its value at zero makes the new difference map g satisfy g(x)(x)=0 and g(x)(y)=g(y)(x); the second identity forces linear dependence on x since g(y) is a covector, and the first makes the resulting bilinear form alternating. Conversely every such form plus any common covector is invisible. This gives 6+binom(6,2)=21 free bits, so the raw number of assignments is 1,395·2²¹=2,925,527,040.

The affine distance proof does not assume that the two untethered optimal halves chose the same 3-bit coordinates; equality across the seam forces their alignment. At the frontier comparison with A203069 this is the extra rigidity: the seam has a unique quotient alignment per affine coset of b, whereas a bounded arithmetic frontier alone need not repeat periodically.

## Why inversion and trace are exceptional in three bits

For q=2^m, consider the same field rule I(0)=0, I(a)=1/a for a≠0. It makes *every* distinct comparison good only for m=1 or 3. For even m, comparisons against zero already fail because Tr(1)=0. For distinct nonzero inputs with ratio r, the comparison is Tr(r+r⁻¹). Write K_q=∑_(r≠0)(−1)^Tr(r+r⁻¹). If all such comparisons were good, then the r=1 term would be +1 and every other term −1, so K_q=3−q.

On the smooth elliptic curve y²+xy=x³+1 over F_q, dividing by x² for x≠0 gives an Artin–Schreier equation with trace Tr(x+x⁻²)=Tr(x+x⁻¹). The unique x=0 point and point at infinity give #E(F_q)=q+1+K_q. Smoothness follows from the partial derivatives of Y²Z+XYZ+X³+Z³: in the affine chart a possible singular point would require x=y=0, not on the curve; the unique point at infinity is smooth. [Hasse's bound](https://geodesic.mathdoc.fr/item/JRAM_1936__175_149968/) gives |K_q|≤2√q, so perfection requires q−3≤2√q, i.e. q≤9. The one-bit case is immediate and the three-bit case is the inverse-orbit calculation in the sharp theorem. Thus the finite-field witness is a low-degree arithmetic exception, not the first member of a perfect inverse/trace family at every odd rank. This statement concerns the inverse/trace rule, not an optimality result for other maps in higher ranks.

### Exact replay

This checks the predicted normalized boundary words (zero or two fibers), their eight affine cosets, the unique nearest-word identity, and the raw count arithmetic. Completeness is the weight argument above, not a search over arbitrary boundary words.

```js
const assert=b=>{if(!b)throw Error('failed')};
const weight=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const par=x=>weight(x)&1;
const affine=[];for(let a=0;a<32;a++)for(let c=0;c<2;c++){
 let t=0;for(let y=0;y<32;y++)if(par(a&y)^c)t|=1<<y;affine.push(t);
}
const F=Array.from({length:8},(_,a)=>15<<(4*a));
const cases=[[0,0]];
for(let a=0;a<8;a++)for(let b=a+1;b<8;b++)cases.push([F[a]^F[b],a^b]);
const cosets=new Map();let checks=0;
for(const [b,c] of cases){
 const key=Math.min(...affine.map(A=>(b^A)>>>0));if(cosets.has(key))assert(cosets.get(key)===c);else cosets.set(key,c);
 for(let a=0;a<8;a++){
   const out=[];for(const A of affine){const E=b^F[a]^A,k=weight(E);assert(k>=4);if(k===4)out.push(E);checks++;}
   assert(out.length===1&&out[0]===F[a^c]);
 }
}
assert(cosets.size===8);
const kernels=(63*62*60)/(7*6*4), gauges=2**21;
assert(kernels===1395&&kernels*gauges===2925527040);
console.log({cases:cases.length,checks,cosets:cosets.size,kernels,assignments:kernels*gauges});
```
