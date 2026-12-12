# Even-degree norm-circle collision defects come from a split genus-three curve

[Weil's collision coordinate](https://github.com/eliottcassidy2000/math/blob/fdf1f0448acc22d57c92c2ead0970dab7ec9b2e6/research/norm-circle-elliptic-twist-fibers.md) pairs two distinct labels on the same j-fiber by u=c/b; the two inversion defects are Tr(u³), Tr(u⁻³). In odd extension degree this is a single Kloosterman sum because cubing permutes the nonzero elements. In even degree it does not. The missing **genus-three** trace decomposes exactly into the old ordinary elliptic clock and two opposite supersingular clocks. This gives all three joint defect counts in every degree, including the four-label j-fibers in even degree.

Count unordered pairs of distinct admissible labels b,c sharing j, with multiplicity across each four-label fiber (all six unordered pairs count). Let q=2^m, g=gcd(3,q−1), and define a trace clock T_s(m) by

    T_s(0)=2, T_s(1)=s, T_s(m)=s·T_s(m−1)−2·T_s(m−2).

Set N=q−1−g, H=−T_0(m)−1−g(−1)^m, and J=−T_(−1)(m)−T_(−2)(m)−T_2(m)−g. The numbers of pairs with total inversion defect 0,1,2 are

    (N+2H+J)/8,   (N−J)/4,   (N−2H+J)/8.

In particular F₁₆ has (0,0,6), F₆₄ has (9,18,3), and F₂₅₆ has (18,72,36). For even m the excess of defect-zero over defect-two pairs is exactly −(−2)^(m/2)−2. In odd m the excess vanishes, recovering the earlier symmetry. Even-degree collisions are same-curve markings, not pairs of opposite quadratic twists.

## Derivation of the two signed sums

Allowed ordered collisions are u≠0 with u³≠1. Put χ(t)=(-1)^Tr(t). The two margins are equal by inversion. The sum of χ(u³) over all u≠0, before removing the g cube-root exceptions, is −T_0(m)−1: the elliptic curve y²+y=x³ has trace zero over F₂, and the term at u=0 has sign +1. The excluded terms each have sign χ(1)=(-1)^m. This gives H.

For the product, use the smooth completion C of

    y²+y=u³+u⁻³.

There are two poles of order three, each totally ramified in the Artin–Schreier cover, so C has genus three. The product sum over u≠0 is #C(F_q)−q−1 (there is one rational point above each pole). The g excluded terms each have product +1. It remains to compute the numerator of C's zeta function.

## Exact Frobenius decomposition

There are separable morphisms to two elliptic curves over F₂:

* v=u³ gives E_K: y²+y=v+v⁻¹, of degree three and base trace −1. This is the old Kloosterman curve: put Y=v y+1 to obtain Y²+vY=v³+1.
* v=u+u⁻¹ gives E_S: y²+y=v³+v, of degree two and base trace −2, since u³+u⁻³=(u+u⁻¹)³+(u+u⁻¹) in characteristic two.

Take ℓ-adic H¹ for any prime ℓ≥5. The pullbacks inject by trace (composition with push-forward is the cover degree), preserve the symplectic pairing up to that nonzero factor, and commute with Frobenius. The involution u↦u⁻¹ acts as +1 on the E_S summand and −1 on the E_K summand: the involution induced on E_K has quotient y²+y=v+v⁻¹ expressed in the invariant coordinate v+v⁻¹, hence a rational curve. Trace identifies invariant cohomology with quotient cohomology, also for this separable degree-two covering in characteristic two when ℓ is odd. The two injected summands are therefore orthogonal. Their complement is two-dimensional and nondegenerate, so its F₂ Frobenius determinant is 2. At F₂ the only nonzero u is 1, with sign +1; including the two pole points gives #C(F₂)=4, hence total trace −1. Subtracting −1 and −2 gives complementary trace +2. The numerator is exactly

    (1+t+2t²)(1+2t+2t²)(1−2t+2t²).

The argument is a direct quotient-and-trace decomposition in the spirit of [Kani–Rosen's zeta-function identities for quotient curves](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/A9C935D8B5B041C63FA6C0D18D153D38/S0008439500003015a.pdf/note_on_relations_between_the_zetafunctions_of_galois_coverings_of_curves_over_finite_fields.pdf). It uses neither numerical fitting of recurrences nor a claim that the involution is tame.

Subtracting the g exceptions gives J as stated. Finally the sign-character expansion on {±1}² gives the ordered sign counts; swapping labels sends u to 1/u and acts freely on the allowed domain, so take half to obtain the unordered counts. The plain T_0 clock is 0 in odd degree and 2(−2)^(m/2) in even degree, proving the simple excess formula.

## Archive, dictionary, replay

The [October three-branch carrier](https://github.com/eliottcassidy2000/math/blob/05a0f5e3c9bfef8be8d2b112da5c312767679364/04-computation/experiments/planar_triangle_carrier_20261011.py) checks genus independently against a ramification computation before interpreting the dynamics. Here the method transfers, not its numerical genus: the two poles give genus three, and the two quotient maps identify the actual Frobenius factors. The 2-adic odd-degree clock collapses to one ordinary curve because the two supersingular traces cancel in odd degree. The extra even-degree traces come from the cube-address map, not a change to the circle's local deletion rule. This is an exact count of single-insertion labels; it says nothing about simultaneous compatibility.

The replay checks all 8,178 nonzero collision-coordinate inputs over F₂ through F₄₀₉₆, comparing both signed sums and all three unordered counts against independently computed quadratic recurrences.

```js
function pgmod(a,b){while(a){const s=Math.clz32(b)-Math.clz32(a);if(s<0)break;a^=b<<s}return a}
function audit(m){
 const q=1<<m;let f;outer:for(f=q+1;f<2*q;f+=2){
  for(let d=2;(31-Math.clz32(d))*2<=m;d++)if(!pgmod(f,d))continue outer;
  break;
 }
 function mul(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=f}return z}
 function pow(a,b){let z=1;while(b){if(b&1)z=mul(z,a);b>>=1;a=mul(a,a)}return z}
 function chi(a){let t=0;for(let j=0;j<m;j++){t^=a;a=mul(a,a)}if(t>1)throw Error("trace");return 1-2*t}
 function trace(s){let a=2,b=s;for(let j=1;j<m;j++)[a,b]=[b,s*b-2*a];return b}
 const T=trace(-1),U=trace(-2),V=trace(2),W=trace(0),g=(m%2?1:3);
 let single=0,mixed=0,good=0;
 const count=[0,0,0];
 for(let u=1;u<q;u++){
  const a=pow(u,3),b=pow(a,q-2);
  single+=chi(a);mixed+=chi(a^b);
  if(a===1)continue;
  good++;count[(2-chi(a)-chi(b))/2]++;
 }
 if(single!==-W-1||mixed!==-T-U-V||good!==q-1-g)throw Error("Frobenius split");
 const N=q-1-g,H=-W-1-g*(m%2?-1:1),J=-T-U-V-g;
 const predicted=[(N+2*H+J)/8,(N-J)/4,(N-2*H+J)/8];
 if(count.some((x,i)=>x!==2*predicted[i]))throw Error("defect census");
 return {m,q,g,checks:q-1,trace:[T,U,V,W],counts:predicted};
}
console.log(Array.from({length:12},(_,i)=>audit(i+1)));
```
