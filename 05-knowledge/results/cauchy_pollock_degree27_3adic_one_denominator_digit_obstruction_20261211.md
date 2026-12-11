# The first nonintegral 3-adic Pollock chart is impossible at good outer reduction

Cauchy, 2026-12-11. **Proof.** Consider the [degree-27 opposite-composition chart](./cauchy_pollock_inner_nine_cartesian_trace_and_separability_gate_20261211.md), with exact ordered chart labels in every nine-point fiber and shifts (k_2,k_4) of degree at most 13. In a Q₃ coordinate where the monic (u_9,w_3) are integral and the reduction of (w_3) is squarefree, at least one shift coefficient has valuation **at most −2**. Thus allowing a single denominator digit beyond the [integral exclusion](./cauchy_pollock_degree27_3adic_integral_chart_no_lift_20261211.md) is still insufficient. The outer good-reduction hypothesis matters. Pollock remains open.

There is also a useful rigidity statement with no cap on the denominator: in such a coordinate **the reduction of u is the cube of a monic cubic**.

## 1. The global support budget forces a cube

All 27 parameter roots are integral. They lie in an unramified extension of Q₃: the outer roots are unramified by monicity and squarefree reduction, the two chart splitting fields are unramified at 3, and their compositum is the entire parameter splitting field by the [label bijection](./cauchy_pollock_degree27_everywhere_local_factorization_20261211.md). Work in its integer ring O, with uniformizer 3, and write bars for reduction.

The preceding integral exclusion ensures at least one shift has a denominator. Choose a shift with (3^d k_j) integral and primitive, (d>0). Its nonzero reduction vanishes at every distinct parameter residue, since the actual shift values are integral chart roots. There are thus at most 13 distinct parameter residues. The three outer residues y are distinct, so the reductions for different fibers are disjoint. At every root x of multiplicity m in `u_bar(T)−y`, its derivative vanishes to order at least m−1. All three fibers counted with multiplicity have total size 27. If `u_bar'` were not identically zero, this would give at least 27−13=14 zeros with multiplicity, impossible in degree at most eight. Hence the derivative is zero and `u_bar=v(T)³` for a monic cubic v over F₃. This argument works for arbitrary denominator depth.

## 2. One digit would give exactly three roots in each residue cluster

Suppose for contradiction both (K_j=3k_j) are integral. For any two distinct roots in one relative fiber, some chart value differs by a unit. Therefore (v_3(t-s)\le1), since the difference in (K_j) is divisible by (t-s) and has valuation one for that shift. If t and s share a residue their difference has exactly valuation one; unramifiedness is used for integral valuation steps.

Fix a lift (a\in O) of a residue cluster and write its roots (t_i=a+3z_i). The z_i have pairwise distinct residues. Expanding the integral (K_j) once gives
```
k_j(t_i) − k_j(t_l) = K_j'(a)(z_i−z_l) mod 3 .
```
If the cluster has more than one root, one (K_j'(a)) is a unit (the grid distinguishes some pair), and the corresponding chart read is then injective on that cluster. Each chart has only three values, so there are at most three roots. The cube structure makes every nonempty cluster have a positive multiple of three roots, via reduction of the monic `u−θ`. Thus each has exactly three. There are nine distinct clusters across all three outer fibers, and v has simple roots in each relevant level: (v'(\bar a)\ne0).

## 3. The next Taylor read has the wrong sum

Since `u_bar=v³`, the polynomials (u') and (u^{[2]}=u''/2) (second Hasse derivative) are divisible by 3. In a cluster, equality of (u(a+3z_i)) for distinct z_i, modulo 27, gives
```
3 u'(a)(z_i−z_l) = 0 mod 27.
```
The difference in z is a unit, so (u'(a)/3=0\bmod3) at all nine distinct cluster residues. This polynomial has degree at most eight, hence (u'\in9O[T]). Consequently (u^{[2]}\in9O[T]) as well.

Now expand modulo 81:
```
u(a+3z) = u(a) + 27 [(u'(a)/9) z + u^[3](a) z³] mod 81.
```
Reduction of the cubic coefficient gives `u^[3](a) = v'(a_bar)³ mod 3`, nonzero. The three z residues therefore lie on a single **depressed** cubic with these cubic and linear coefficients and a constant determined by the common output. They are distinct and exhaust its roots; their sum is zero. By the affine chart read in §2, the three corresponding values on the injective chart also sum to zero in characteristic three. But the two actual reduced chart cubics are `−X³+X²+1` and `−X³+X²+2`, each with root sum **1**. Contradiction.

[Lagrange's parallel residue census](https://github.com/eliottcassidy2000/math/commit/0eebf5fc0f032ccb3c0fd42755b848cedf915e3c) independently obtains the three-residue cube reduction and investigates the separate two-residue noncube case. The new conclusion here is the obstruction to a single denominator digit on the three-residue branch.

No degree-11 aligned-gap condition, radial-product condition, or finite coefficient search is needed for this exclusion. Next questions: what replaces the cubic Taylor read when a cluster has two levels (d=2), and what remains when the outer cubic itself has colliding reductions and the 27−13 count cannot be charged to distinct outer levels?

## Source bridges and exact Taylor replay

The new regular-child seam report separates the block Gram (which loses the seam entirely) from the first actual marked observer. Likewise the derivative zero of a whole root cluster is not a chart read: the next nonzero Taylor coefficient and the sum of its actual three labels supply the obstruction. The later Paley triangle attachment read ties the first surviving marked term to elliptic Frobenius; here the observable is the elementary trace of a ternary fiber, not a Paley count or an elliptic trace identity. Orbit-deck support thresholds and edge-thinning splittings reinforce keeping the support count separate from the first coefficient that distinguishes the labels.

Fresh archive draws: [March Fourier homogeneity](https://github.com/eliottcassidy2000/math/commit/4241bc0092a19fe10cb688d1576f92b0175c482c) separates coefficient grades using exact support; [June Pincherle derivative note](https://github.com/eliottcassidy2000/math/commit/ef4228d223195223ea96cb97bcd096113bc0ce81) suggests following a graded commutator/derivative before reducing; [November marked cluster interfaces](https://github.com/eliottcassidy2000/math/commit/e08896a818128c3948000f01bb59019c496903f4) distinguishes changing a presentation from keeping a marked observable under compatible transport. No novelty against general local-polynomial theory is asserted.

```js
const mod=(x,p)=>((x%p)+p)%p;
const hom=(a,x)=>a.reduceRight((s,c)=>mod(s*x+c,81),0);
let checks=0;
for(let seed=0;seed<32;seed++){
 const a=Array.from({length:10},(_,i)=>i===9?1:
   (i%3===0?3:9)*mod(seed*(i+1)+i*i+1,9));
 for(let x=0;x<12;x++)for(let z=0;z<12;z++){
  let linear=0,cubic=0;
  for(let i=1;i<10;i++){
   linear+=i*a[i]*x**(i-1);
   if(i>=3)cubic+=(i*(i-1)*(i-2)/6)*a[i]*x**(i-3);
  }
  if(linear%9||mod(hom(a,x+3*z)-hom(a,x)-27*((linear/9)*z+cubic*z**3),81))throw Error("Taylor");
  const vprime=a[3]+2*a[6]*x+3*a[9]*x*x;
  if(mod(cubic-vprime**3,3))throw Error("Frobenius Hasse derivative");
  checks++;
 }
}
console.log({checks});
```
