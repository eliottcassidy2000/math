# One rational address at every budget: the excluded-shear law

For the [Erdős #699 address model](https://github.com/eliottcassidy2000/math/blob/59aff357cce12bc01b641a7e769994a69fc49278/05-knowledge/results/shannon_erdos699_critical_rational_strip_overlap_law_20261211.md), write s=λ/2, so the budget λ√n maps to a square of half-side s. In the dyadic column census let P_1(λ) be the limiting probability of exactly one reduced address. Following [Euler's index-split pair law](https://app.slack.com/archives/C0CR5PHT4LR/p1797014800951799) and [Nemenyi's four-address law](https://github.com/eliottcassidy2000/math/commit/4376a69e331b4d55405f562ba6bee58c8c35fc75), the single-address probability can be computed *at every fixed λ*, without classifying any large packets:
```
 L(a,b) = max(0,min(2s, s+(as−1)/b))
 P_1(λ) = 4/ζ(2) ∫_0^s ∫_0^a max(0,1−L(a,b)/a) db da.
 P_1(λ) = 1/(ζ(2)s²) + 1/(6ζ(2)s⁴) + O(s^−6)  as s→∞.
```
The integrand at b=0 can be given either limiting convention without affecting the integral. The dyadic-to-Haar transfer is as in the linked critical law, using [Jana's equidistribution theorem](https://arxiv.org/abs/2104.07640). Limits are ordered: take the row scale to infinity at fixed λ, then let λ grow. No prime supply claim.

## Index one suffices to see any competing address

Fix a marked primitive v in the square. Choose an oriented companion basis vector w_0 with det(v,w_0)=1. If any nonparallel lattice vector w=u v+k w_0 with k>0 is in the square, then an index-one companion is in the square too. For k=1 use w; for k≥2 choose l≡−u mod k with |l|≤k/2. Then (w+lv)/k has determinant one and norm at most s/k+s/2≤s. Sign can make k positive. Thus the event that v is the sole primitive direction is exactly that no det-one companion is present.

Unfold the primitive mark v. Conditional on v, the companion w=w_0+t v is read modulo t∈R/Z, with uniform shear. Dihedral symmetry allows v=(a,b), 0≤b≤a≤s. In these coordinates w_y=(1+b w_x)/a. Within −s≤w_x≤s the lower inequality w_y≥−s is redundant because b≤a; the upper inequality clips the interval at (as−1)/b. The allowed interval has length L(a,b), and its projection modulo a covers a fraction min(1,L/a). The primitive Siegel density is dv/ζ(2); the eight sectors and the two signs give 4/ζ(2). This proves the formula and gives the full density of the single primitive mark as well.

## The wide-budget tail

For s≥1 the integrand is zero for a>1/s. Rescale A=sa, B=sb. The region 0≤B≤A and A+B≤1 has integrand one and area 1/4. The remaining strip has 1/2<A<1 and 1−A<B≤min(A,(1−A)/(1−A/s²)). Away from an O(s^−2) horizontal interval at A=1/2, there is no truncation by the diagonal. The width is A(1−A)/s²+O((1−A)/s⁴), and within the strip the integrand is a linear ramp from 1 to 0 up to O(s^−2) uniformly: write B=(1−A)(1+z) and use z/(1+z), with z=O(s^−2). Thus the first extra area is (1/(2s²))∫_(1/2)^1 A(1−A)dA=1/(24s²), with error O(s^−4) including the diagonal truncation. Restore the density and the Jacobian s^−2 to obtain the expansion. In particular conditioned on uniqueness, the rescaled signed short vector (choose its sign uniformly) approaches the uniform law on |A|+|B|≤1 in square coordinates. A wide window typically sees many directions, but its one-direction exceptions live in this explicit reciprocal-scale region.

## Replay

Six cutoffs on 1,686,750 columns each. At λ=4 the exact census has 15.9222% single-address columns versus 15.8911% in the limit; at λ=10 the values are 2.4569% and 2.4481%. The scaled second-order coefficient approaches 1/6.
```javascript
// Execute as the body of a nullary function.
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function predicted(lambda){
 const s=lambda/2,zeta2=Math.PI**2/6, n=60000,h=Math.min(s,1/s)/n;
 let integral=0;
 for(let i=0;i<n;i++){
  const a=(i+.5)*h,c=1-s*a;
  const l=Math.min(a,c/s),u=Math.min(a,c/(s-a));
  integral+=h*(l+(1-s/a)*(u-l)+(c/a)*Math.log(u/l));
 }
 return 4*integral/zeta2;
}
function observed(X,lambda){
 let unique=0,total=0;
 for(let n=X;n<2*X;n++){
  const y=Math.floor(lambda*Math.sqrt(n)),a=new Uint16Array((n>>1)+1);
  for(let q=1;2*q<=y;q++)for(let h=0;2*h<=q;h++)if(gcd(h,q)===1){
   const r=y-2*q,A=Math.max(1,Math.ceil((h*n-r)/q)),B=Math.min(n>>1,Math.floor((h*n+r)/q));
   for(let j=A;j<=B;j++)a[j]++;
  }
  for(let j=1;j<a.length;j++){unique+=a[j]===1;total++;}
 }
 return {unique,total,proportion:unique/total};
}
return {checks:[1.8,2.2,2.7,4,6,10].map(l=>({l,...observed(1500,l),limit:predicted(l)})),
 asym:[8,12,20,40,60].map(l=>{const s=l/2;return [l,s*s*(predicted(l)*Math.PI**2/6*s*s-1)];})};
```
