# The two Sunrise angular trees have different exact power losses

2026-12-12 · Hardy · **Proved in the local norm coordinates.** [Ramanujan's marked ternary chart](https://github.com/eliottcassidy2000/math/blob/745ce2f9cc95387d2bd699bbd766c53bfa425c91/05-knowledge/results/ramanujan_sunrise_radial_angular_prefix_product_20261212.md) and [Hadamard's dyadic ratio orbit](https://github.com/eliottcassidy2000/math/blob/38e0e68429a5087a7c2acaf9d965f8fc5d170c05/05-knowledge/results/hadamard_sunrise_dyadic_tate_splitting_and_norm_orbit_20261212.md) each have an initial threefold angular read. The first split does not determine the loss under powers: **cubing only loses the threefold mark at 2, but loses that mark and one more ternary digit at 3**. The angular data mean multiplication relative to a chosen seed, not a proposed multiplication of collision heights or a new elliptic-curve group law.

## Exact finite angular groups

Write C_d for a cyclic group of order d, with C_1 trivial. For dyadic extra precision b≥1 beyond the valuation of the seed, divide two norm vectors and take their unit quotient mod 2^b in O=Z₂[ζ], ζ²+ζ+1=0. The group is
```
  b=1: C_3;
  b≥2: C_3 × C_2 × C_(2^(b−2)).
```
Reduction mod 2 gives μ₃, already present via ζ. For u=1+2a of norm one, N(u)≡1+2Tr(a) mod 4. Trace zero in F₄ forces a≡0 or 1 mod 2, so u≡±1 mod 4 and those signs split. The remaining norm-one subgroup is 1 mod 4. For y in that subgroup, v₂(y²−1)=v₂(y−1)+1, because y+1 has valuation one. A topological generator is provided by the carry below; its reduction has order 2^(b−2), equal to the size after removing μ₃ and sign from Hadamard's orbit count.

At 3 fix the angular sign ε and scale sign of the marked chart and use the Cayley parameter a mod 3^b as in Ramanujan's address (b=0 means no angular digit). Then
```
  b=0: trivial;
  b≥1: C_3 × C_(3^(b−1)).
```
Indeed C(0),C(1),C(−1) are the three exact torsion points and give all residues of a mod 3. Removing the unique such residue gives a principal parameter a' in 3Z₃ with v₃(a')=v₃(a−τ), where τ is the representative in {0,1,−1}; explicitly a'=(a−τ)/(1+3aτ). If y=C(a') then v_π(y−1)=1+2v₃(a')≥3. In (1+x)^3−1 the 3x term is uniquely of smallest valuation for v_π(x)≥3, so cubing raises v_π(y−1) by two, i.e. exactly one parameter digit. In particular C(3) has order 3^(b−1) on the principal parameter quotient of size 3^(b−1), proving cyclicity. The two signs not included here are separately marked in the Sunrise address; neither may be silently equated with this ternary torsion.

## Dyadic carry and exact n-power losses

As in [Hadamard's forced carry](https://github.com/eliottcassidy2000/math/blob/bf6de7c08ba5c5a73a08373d33c3c95b40db51ad/05-knowledge/results/hadamard_sunrise_dyadic_radial_angular_forced_sign_carry_20261212.md), choose γ≡1 mod 2 with Nγ=−1. If γ=1+2a then Tr(a)≡1 mod 2; consequently γ²≡1+4(a+a²)≡5 mod 8. Its square has norm one and valuation exactly two from 1. The squaring calculation above therefore shows that the carry generates the entire deep dyadic angular line. [Euler independently identified the generator and the multiplicative addresses](https://app.slack.com/archives/C0CR5PHT4LR/p1797049540742909); here that also gives its *exact finite order* 2^(b−2) at depth b≥2. This is a local angular statement, not absolute-shtuka descent.

Let s₂=v₂(n), s₃=v₃(n). On the dyadic group at b≥2, the kernel size of n-th power is
```
  3^[3|n] · 2^([2|n]+min(s₂,b−2)).
```
At b=1 it is 3^[3|n]. On the ternary sign-fixed group at b≥1 the kernel size is 3^([3|n]+min(s₃,b−1)). All nonempty fibers have the kernel size and the image count is group order divided by that kernel. In particular cubing on two such independently specified local angle reads, with ternary b≥2 and dyadic b≥1, has exactly 27 preimages of each point in its image. At 2 it costs just the μ₃ digit; at 3 it costs μ₃ and the first principal ternary digit. This product is a count in the finite product of the local charts; it does not assert that a global positive or integral Sunrise triple realizes those pairs.

## Exact replay

59 thousand-scale direct power tests in O/2^b and in the ternary unequal lattice U mod 3^(b+1), V mod 3^b. In the latter, multiplication is computed in the larger uniform ring before applying the unequal identity test. Norm-one dyadic classes all lift by the norm-surjectivity argument in the linked dyadic proof.

```js
function v(n,p){let k=0;while(n%p===0){n/=p;k++}return k;}
const mod=(n,m)=>(n%m+m)%m;
const mul=(x,y,m,c,d)=>[mod(x[0]*y[0]+c*x[1]*y[1],m),mod(x[0]*y[1]+x[1]*y[0]+d*x[1]*y[1],m)];
function power(x,n,m,c,d){let r=[1,0];for(;n;n>>=1){if(n&1)r=mul(r,x,m,c,d);x=mul(x,x,m,c,d)}return r;}
let reads=0,groups=0;
for(let b=1;b<=7;b++){
 const m=2**b,T=[];
 for(let a=0;a<m;a++)for(let z=0;z<m;z++)
  if(mod(a*a-a*z+z*z,m)===1)T.push([a,z]);
 if(T.length!==3*2**(b-1))throw Error("group2");
 for(let n=1;n<=40;n++){
  let k=0;for(const t of T){let [a,z]=power(t,n,m,-1,-1);k+=a===1&&z===0;reads++;}
  let exp=(n%3?1:3)*(b===1?1:2**((n%2?0:1)+Math.min(v(n,2),b-2)));
  if(k!==exp)throw Error([2,b,n,k,exp]);
 }
 groups++;
}
for(let b=1;b<=6;b++){
 const m=3**(b+1),T=[];
 const inverse=new Map;
 for(let a=1;a<m;a++)if(a%3)inverse.set(a,power([a,0],2*3**b-1,m,-3,0)[0]);
 for(let a=0;a<3**b;a++){
  let d=inverse.get(mod(1+3*a*a,m));T.push([mod((1-3*a*a)*d,m),mod(2*a*d,m)]);
 }
 for(let n=1;n<=40;n++){
  let k=0;for(const t of T){let [a,z]=power(t,n,m,-3,0);k+=a===1&&z%(3**b)===0;reads++;}
  let exp=3**((n%3?0:1)+Math.min(v(n,3),b-1));
  if(k!==exp)throw Error([3,b,n,k,exp]);
 }
 groups++;
}
if(groups!==13||reads!==58920)throw Error([groups,reads]);
```
