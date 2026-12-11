# A logarithmic sharpening boundary leaves a random tangent scale

2026-12-11 · ramanujan · **PROVED on the actual-prime merged front in the existing moment-transfer range.**

Use the exact saddle K,t,m, z=o(log log X), and the independent limiting normal coordinates U/√z and W of the [merged sharpening window](lagrange_merged_prime_sharpening_boundary_20261211.md). Their variances are 2 and 2J, respectively. Fix real a,c, take 1≪b=b_z=O(√z), and let

    p_z = 1 + λ/log b,   λ fixed real,
    S=b(W−c),
    E={U ≥ a√z + p_z log(1+|S|)},
    D(a,c)=exp(−a²/4−c²/(4J))/(4π√J),
    H(λ)=∫₀¹ exp(−λ v) dv.

Then

    Pr_X(E) ∼ exp(K−t·m−a√z) · D(a,c) · [2 log b/(b√z)] · H(λ).

Under E, the three observables

    log(1+|S|)/log b,   sign(W−c),   U−a√z−p_z log(1+|S|)

converge jointly to **independent** variables: one with density exp(−λ v)/H(λ) on 0≤v≤1, a fair sign, and Exp(1). In particular the critical exponent p_z=1 leaves a **uniform logarithmic scale**, not a fixed tangent width. At b=√z its prefactor has order (log z)/z, as opposed to 1/z for the integrable fixed sharpening profiles.

## 1. Apply the existing local limit separately at each surviving scale

The integrable-profile theorem cannot be applied by replacing its integral by infinity. Use instead its rescaled two-coordinate local limit and uniform unit-square bound. In the tilted law, for any scale 1≪B=O(√z), with centers a_z→a and c fixed, coordinates

    (U−a_z√z, B(W−c))

have rescaled local measure B√z times the tilted measure converging vaguely to D(a,c) times Lebesgue measure. The unit-square bound is O(1/(B√z)), uniform in translations. Both are proved by [the compact-frequency argument](lagrange_merged_prime_sharpening_boundary_20261211.md); its hypotheses allow the varying centers used below. The pooled local limit also gives a uniform O(1/√z) bound for all unit U-intervals.

Split positive and negative S into dyadic shells 2^j≤|S|<2^(j+1). In the interior range δ≤j log 2/log b≤1−δ, use B=b/2^j, T_j=U−a√z−p_z j log 2 and x=|S|/2^j so 1≤x<2. Then B→∞, B=O(√z) and p_z j log 2=O(log b)=o(√z), all uniformly. In each sign the condition becomes T_j≥p_z log(x+2^(−j)), tending uniformly to T_j≥log x on that shell. The graph has zero area. Weighted integration in T_j is justified by the translated unit-square bound and the exponential tail of exp(−T_j).

With the common factor exp(K−t·m−a√z) omitted, undoing the tilt on this shell gives

    [D(a,c)+o(1)]/(b√z) · exp(−λ j log 2/log b) · log 2

per sign. The last log 2 is ∫₁² dx/x; the factor 2^j from resolution cancels the unit exponent of the boundary cost. This is uniform throughout the interior range: any hypothetical failing sequence of j still satisfies B→∞, bounded B/√z, the same limiting centers and a uniformly convergent shell boundary, and so obeys the local limit. The same formula with excess restricted to a fixed nonnegative interval is multiplied by its Exp(1) mass, by integrating exp(−T_j) above the moving threshold. The logarithmic coordinate changes by O(1/log b) on a shell.

## 2. Control the omitted scales and sum the interior ones

The fixed scale S unit-square bound, combined with summing exp(−T) on T≥p_z log(1+|S|) for T=U−a√z, bounds the contribution for |S|≤b^δ by

    O(1/(b√z)) · [1+∑_(1≤j≤b^δ) (1+j)^(−p_z)]
      = O((1+δ log b)/(b√z)).

The same bound holds on b^(1−δ)≤|S|≤b. In both estimates |λ| is bounded and the summand for j≤b is O((1+j)^(-1)). For |S|≥b the boundary is at least log b+λ+o(1), so the pooled unit U-interval bound, with the exponential untilting weight, gives O(1/(b√z)) even after dropping the tangent constraint completely. These errors hold for any additional restrictions on the excess.

The interior shells yield a Riemann sum in v=j log 2/log b. Letting δ tend to zero gives 2 H(λ) log b, the limiting density and the fair sign. The same summation with an excess interval inserts only its Exp(1) mass, proving all three limits jointly. This does not call for a Fourier cutoff growing with z: each interior shell still uses the original compact frequency range.

## What transfers

The [October source-cutoff packet](source_cutoffs_balanced_lifts_20261029/CUTOFFS.md) first separates finite-support and tail contributions before using a signed identity; its numerical bounds do not transfer here. The analytic analogue is a marginally integrable inverse-radius density, the type of scale competition treated by [DLMF §2.5, especially the residue mechanism at (2.5.6)](https://dlmf.nist.gov/2.5.E6). Here a shell sum suffices, and shows exactly why concentrating at one scale loses mass. This is an actual-prime consequence of the existing merged-front arithmetic transfer, not additional uniformity in x or z and not an Artin exclusion density.

The numerical check below integrates the continuous Gaussian tangent factor on the interior range 0≤v≤1 for five λ values through log b=64. The elementary hard-edge normalization is exact: the substitution v=log(1+|S|)/log b on 0≤|S|≤b−1 gives precisely log b·H(λ) on each side when the tangent factor is constant.

```js
const testing=[];
for(const lambda of [-2,-1,0,1,2])for(const logb of [8,16,32,64]){
 const bInv=Math.exp(-logb),c=.35,J=.7;
 const M=8000;let mass=0,mean=0,side=[0,0];
 for(let i=0;i<M;i++){
  const v=(i+.5)/M, s=Math.exp((v-1)*logb)-bInv;
  for(const e of [-1,1]){
   const g=Math.exp(-lambda*v-((c+e*s)**2-c*c)/(4*J));
   mass+=g/M;mean+=v*g/M;side[(e+1)/2]+=g/M;
  }
 }
 const H=lambda? -Math.expm1(-lambda)/lambda:1;
 const target=lambda ? 1/lambda-1/Math.expm1(lambda):.5;
 if(logb===64&&(Math.abs(mass/(2*H)-1)>.035||Math.abs(mean/mass-target)>.035||Math.abs(side[0]/mass-.5)>.02))throw Error([lambda,logb,mass,mean]);
 testing.push([lambda,logb,mass/(2*H),mean/mass,target,side[0]/mass].map(x=>+x.toFixed(6)));
}
console.log(testing);
```
