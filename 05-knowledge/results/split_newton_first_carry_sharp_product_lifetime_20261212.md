# Sharp lifetime at the first higher-order split-sheet carry

**Proved for equal-order marked split port groups.** Continue the [first Newton carry](https://github.com/eliottcassidy2000/math/commit/6b787a729ef7dded8e9a03f636600b3ef43c9a2c). Let G=(C_(p^A))^d, A≥2, O=ℤ_p[ζ_(p^A)], π=ζ_(p^A)−1 and t_i=g_i−1. Read all split character values at precision π^(p+1) and write K for the invisible ideal in O[G]/π^(p+1). Put B=p^(A−1)−1 and Q=dB. Then the **greatest number of hidden factors with nonzero product** is

    Q + floor((d(p−1)+p)/(p+1)).

The nilpotence index is one larger. The result concerns split evaluations over this ramified coefficient ring and should not be applied to ordinary rational-sheet measurements.

## 1. Generators and their two separate bounds

Write F_j for the ordinary π-and-t weight ≥j ideal as in the preceding note. The first Newton carry proved K=F_(p+1)+(N_p(g_i):1≤i≤d). In total weight p, the degree-p polynomial N_p(g_i) is precisely

    v_i=t_i^p−π^(p−1)t_i,

since (ζ^u−1)/π ≡ u mod π for 0≤u<p, and ∏_(u∈F_p)(T−u)=T^p−T. The difference between N_p(g_i) and v_i has weight at least p+1, so K=F_(p+1)+(v_i).

Each special generator v_i satisfies v_i^(B+1)=0 in the measured ring. Except for p=2,A=2, the valuation of p is p^(A−1)(p−1)≥p+1. The ring at this precision has characteristic p and t_i^(p^A)=0; apply the p^(A−1)-power Frobenius, and the π term vanishes too. For p=2,A=2, modulo π³ one has 4=2π=0, t_i^4=−6t_i²=π²t_i², and 2π²=0. Thus (t_i²−πt_i)²=0 directly, as needed. This proof does not silently substitute characteristic two for the exceptional mixed-characteristic ring.

## 2. Sharp total budget and a witness

In a nonzero product of j invisible factors, expand each factor using the displayed generators. Any surviving term uses q≤Q special factors (each index at most B); the other j−q factors have weight at least p+1. All scalar multipliers have nonnegative weight. The total weight is therefore at least (p+1)j−q. The marked t-basis has exponents ≤p^A−1 per variable, and coefficients vanish once their π-order exceeds p. No nonzero element can have weight greater than D=d(p^A−1)+p. Combining the bounds gives

    j ≤ floor((D+Q)/(p+1))
      = Q+floor((d(p−1)+p)/(p+1)).

For equality, take v_i^B for each i. Their leading term in π is ∏ t_i^(pB) with coefficient 1. There remains room for up to p−1 t-occurrences in each variable and up to p copies of π. Distribute h(p+1) of these available occurrences into h plain monomials of weight p+1, where h=floor((d(p−1)+p)/(p+1)). Multiply by those h monomials. The leading term in π has all t exponents below p^A and π-order at most p, so it is nonzero. Every other term contains a higher power of π and cannot cancel it; reducing a wrapped t power never lowers a π valuation. This constructs a product with exactly Q+h hidden factors.

For example C4×C4 at precision π³ can retain a product of three hidden corrections: (t₁²−πt₁)(t₂²−πt₂)(π²t₁). Its leading term is π²t₁³t₂². Ordinary total-degree counting on the uncorrected filtration would predict a maximum of two. The extra Newton digit therefore changes composition, not merely the size of a fiber.

### Small distributive replay

Enumerates the costs of all permissible numbers of special factors against the monomial capacity and checks agreement with the closed lifetime. The exceptional C4 algebra is also checked directly using t⁴=2t² and π²=2 in the measured ring.

```js
let cases=0;
for(const p of [2,3,5,7,11])for(let A=2;A<=4;A++)for(let d=1;d<=9;d++){
  const B=p**(A-1)-1,Q=d*B,D=d*(p**A-1)+p;
  let best=0;
  for(let q=0;q<=Q;q++)best=Math.max(best,q+Math.floor((D-p*q)/(p+1)));
  if(best!==Q+Math.floor((d*(p-1)+p)/(p+1)))throw Error([p,A,d]);
  cases++;
}
const rel=(a)=>{a=a.slice();for(let i=a.length-1;i>=4;i--){a[i-2]=(a[i-2]||0)+2*a[i];a[i]=0;}return a.map(x=>(x%4+4)%4);};
if(rel([0,0,2,0,1]).some(x=>x))throw Error("C4 exceptional square");
console.log(cases);
```
