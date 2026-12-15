# Exact cost of each axis order for the bare first higher Roth output

This extends the [first-block matched-pair calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2653ea020acbc646739b973a8bf38a7a7c2f30ec/research/roth-depth-two-matched-pair-axis-cancellation-cost.md), in the **constant output coefficient** sector, to every axis order. The inputs remain independent. In this sector nonlinear donor terms cannot improve the answer. The source terminal caps are not identified with this sector.

Let p>d≥2, p prime, and consider the first two Witt coordinates of the binomial graph over F_p:
    
    z=x^d+y^d,
    w=d x^m u+d y^m v+C(x,y),    m=p(d−1).
    
Here C is the mixed Witt carry, homogeneous of degree pd and a polynomial in x^d,y^d; for the standard convention it is the reduction of (x^(pd)+y^(pd)−(x^d+y^d)^p)/p. Assign raw weights (1,1,c,p,p,pc) to (x,y,z,u,v,w), with 0≤c<d. Include only polynomials with literal coefficient of w equal to 1, but allow arbitrary other terms, including nonlinear terms. For L≥1, require the full image to be in (y^L), allowing zero. Write
    
    h=floor(m/d), s=ceil(L/d), K=max(0,h−s+1).
    
Then the least raw weighted degree is **pd−(d−c)K**. At p=5,d=3,c=2 the successive plateaus are 12 for orders 1–3, 13 for 4–6, 14 for 7–9, and 15 from 10 onward. At p=11,d=5,c=4 there is one extra raw unit per block of five, from 47 up to the literal 55. There is no cost advantage over writing y^L for 1≤L≤pd; for L>pd the projected component buying divisibility is the exact relation, not a nonzero image of that component.

## Lower bound, including arbitrary nonlinear terms

Independently of the raw prices, use the true homogeneous grading (1,1,d,p,p,pd). The graph map is homogeneous and (y^L) is a homogeneous ideal. Project to grade pd, where w occurs only as bare w. In its image, project to the coefficient of u. A head polynomial of true grade m must represent −d x^m modulo y^L. Other donor monomials cannot affect this equation, even in an arbitrary nonlinear presentation.

In the target y-exponent class zero mod d put t=y^d/x^d, just as a coefficient index (no integral localization is required). After removing x^m, head monomials with z-exponent at least k span precisely
    
    (1+t)^k · polynomials of degree ≤h−k, modulo t^s.
    
Indeed all such monomials give t^b(1+t)^a for a≥k, a+b≤h, and a=k already supplies a spanning family. A cap W in the u lane requires exponents a with pd−(d−c)a≤W. To represent 1 with k>0, the Taylor series of (1+t)^(-k) must have no forced coefficients after degree h−k but before s. Its first forbidden coefficient, at h−k+1, is ±binom(h,h−k+1), nonzero since h<p. Thus the largest allowed minimum exponent is K. For k>h there is no monomial to begin with.

## Upper bound, with all donor terms retained

Take the cheapest u expression given by the truncation above. When K>0, L≤dh≤m, so the v term is already in (y^L). The scalar carry is x^(pd) times a polynomial C_0(t) of degree at most p. For it the same span rule uses h'=p and the same k=K. Truncate (1+t)^(-K) C_0(t) modulo t^s; it has degree at most s−1≤p−K, so it can be represented without exceeding the same cap. The scalar candidate and the u coefficient are polynomial, since all spans were described by actual head monomials. The bare w costs pc, no more than the stated bound. When K=0 the literal graph relation costs pd and works at all L. For a nontrivial check, the v coefficient at L=m is still d y^m; it was never specialized away.

The linear algebra replay below used 651 lengths at primes 3,5,7,11. It generates monomial columns rather than using the inverse-series proof, checks the exact u obstruction and admissibility of the scalar lane. The v lane either vanishes mod y^L (positive K) or is removed literally.

A useful next test is to prescribe a **nonconstant** w coefficient before projecting. Then at higher true grades multiple w powers can enter the same coefficient equations, so this proof does not rule out nonlinear gains. Also distinct: the [marked vertical lane](https://github.com/eliottcassidy2000/math/blob/20ce449d0584d2cb4510f373303ece2f54abdeb9/research/roth_binomial_lowest_weight_vertical_lane_named_clearance.md) and the [bounded-membership transport with enlarged caps](https://github.com/eliottcassidy2000/math/blob/9cea62b27c13ba40dd456decc56ee6eb65b2ef1d/research/absolute_shtuka_roth_all_depth_graph_derivative_bounded_membership_transport_20261215.md). Neither the one-axis congruence nor a cheaper presentation implies terminal membership or nonzero evaluation.

## Archive crosswalk

- [Matched higher addresses](https://github.com/eliottcassidy2000/abstract-structures/blob/88f6144a29d92174b3dd6bffaa215fea7d9e394d/abstract-concepts/matched-higher-witt-addresses-axis-filtration.md) → [weighted staircase translation](https://github.com/eliottcassidy2000/translations/blob/9c4e9c73211b85a1acdc8a00aaa31c17f53b47d5/absolute-shtuka/heraclitus_split_budget_to_hermite_puncture_20261215.md) → [absolute-shtuka target](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/README.md). The transfer is a common factor imposing a rigid lower bound despite allowing more presentation generators.
- [Carry overlap](https://github.com/eliottcassidy2000/abstract-structures/commit/1040c6cfc4cf9a552e116a54a5c7ee36210825c0) → [colliding-factor translation](https://github.com/eliottcassidy2000/translations/commit/8ac0a8b51336c525fdd596037e49448a262e3132) → [fractional vs integral disclosure](https://github.com/eliottcassidy2000/absolute-shtuka/blob/940dcf72a8fc1e9ebba6b7106b2e170877a914b2/notes/overlapping-carry-disclosure-downset-lp-integrality-gap.md). Here the low weight isn't just a relaxation: actual head monomials realize it. The analogy is about testing the lift, not an identification with an LP.
- [5](https://github.com/eliottcassidy2000/numerology/blob/main/5/README.md) and [11](https://github.com/eliottcassidy2000/numerology/blob/main/11/README.md) are cross-indexes only.

```js
function check() {
function bin(n,j){let a=1;for(let i=1;i<=j;i++)a=a*(n-i+1)/i;return a;}
let n=0;
for(const p of [3,5,7,11]) for(let d=2;d<p;d++) {
 const m=p*(d-1),h=Math.floor(m/d),mod=x=>(x%p+p)%p;
 for(let L=1;L<=m+1;L++){
  const s=Math.ceil(L/d),K=Math.max(0,h-s+1);
  function fits(N,k0,f){
   const basis=[];
   function insert(v){for(let j=0;j<s;j++)if(v[j]){if(!basis[j]){basis[j]=v;return true;}
    const a=v[j],b=basis[j][j];for(let i=j;i<s;i++)v[i]=mod(b*v[i]-a*basis[j][i]);}return false;}
   for(let k=k0;k<=N;k++)for(let b=0;b<=N-k&&b<s;b++)
     insert(Array.from({length:s},(_,i)=>i<b||i>b+k?0:mod(bin(k,i-b))));
   return !insert(Array.from({length:s},(_,i)=>mod(f(i))));
  }
  if(!fits(h,K,i=>i===0?1:0)||fits(h,K+1,i=>i===0?1:0)||
     !fits(p,K,i=>i===0||i>=p?0:-bin(p,i)/p)) throw Error([p,d,L,K]);
  n++;
 }
}
return n;
}
console.log(check());
```
