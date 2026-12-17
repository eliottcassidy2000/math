# Exact unmarked power-axis Mondrian frontier: one genuine fourth-power exception

Take the fixed 24-piece layout with primitive sides \(24\cdot672\) and \(24\cdot275\). The multipliers are \(x^k,y^k\), \(k\ge2\), with positive roots and budget \((xy)^k\le B\). This is an exact finite-budget algorithm, complementing the [higher-power Roth asymptotics](https://github.com/eliottcassidy2000/math/blob/96c6aef46a8446a10ee6231c69dbc8541e7f2097/research/mondrian-power-axis-directional-primitive-congruence-roth.md); it does not improve Roth or make the higher-degree path periodic.

## The entire power-wall census

The [262 affine walls](https://github.com/eliottcassidy2000/math/blob/a76ace31fac7516aa302658e1b14dc1137dd1612/research/mondrian-24-affine-shape-walls-signed-permutation.md) have ratios \(A/(w_iw_j)\). For a positive rational wall \(r\ne1\), its exact possible power degrees are the divisors of \(\gcd_p |v_p(r)|\). Factoring the numerators and denominators gives only these forbidden root ratios:
- \(k=2:\ 1,3/2,3/8,1/4,3/16,4/3,5/4\).
- \(k=4:\ 1,1/2\). The latter comes from the genuine tile seam at stretch \(1/16\).
- Every other \(k\ge3:\ 1\) only.

## The exact frontier

Put \(\alpha_k=(275/672)^{1/k}\). Use the Stern–Brocot search path to \(\alpha_k\), rejecting its forbidden root ratios, and comparing exact integer aspect values at affordable nodes. Then:
- For \(k=2\), this is the [full Pell-frontier algorithm](https://github.com/eliottcassidy2000/math/blob/ce367b5e08a710c027e89d24ac59add9b696e6fb/research/mondrian-square-axis-complete-pell-stern-brocot-aspect-frontier.md).
- For every \(k\ge3\) **except 4**, the search path alone gives the exact optimum at every budget. Proof: every off-path ratio is strictly dominated by its closer cheaper divergence ancestor unless that ancestor is \(1/1\). In that case the fraction is greater than 1. Swapping its roots gives its reciprocal, with the same budget, a legal ratio, and strictly closer to \(\alpha_k<1\) in logarithmic distance. This eliminates all such off-path optima.
- For \(k=4\), there are exactly two exceptional strict aspect records off the legal path: \((2,1)\) for \(2\le xy\text{-cap}<3\), and \((1,3)\) for \(3\le xy\text{-cap}<6\). The \(xy\)-cap is the integer part of the fourth root of \(B\). The first legal path record is \((2,3)\). At that budget its aspect \((3/2)^4/(672/275)\) is below \(672/275\), so it beats every ratio greater than 1; it also beats every ratio below \(1/2\), sitting strictly between those and the target. These are all cones losing their divergence ancestors to a wall, since the initial forbidden nodes are \(1/1\) and \(1/2\), and the target exceeds \(2/3\). Before cap 6, enumeration is only of the positive pairs with \(xy\le5\). There is no feasible board below cap 2.

For \(k=4\), the physical budget breakpoints are therefore \(16,81,1296\). This is a geometric effect of the actual width products, not an asymptotic Diophantine approximation loss. No auxiliary factoring or shape search is needed after the two initial corrections. A simple streamed algorithm enumerates mediants up to the root product cap and takes the best legal one; no claim of a uniform polynomial-time bit bound in degree is made.

Archive draws: [K3 CM attractor charts](https://github.com/eliottcassidy2000/math/commit/c4f741e8b51b31b728489d57194db634d17827b2), [Fourier–Dirichlet residue tomography](https://github.com/eliottcassidy2000/math/commit/07845fb3c8c4722b9cf3540d36c7647f5e70e086), and [level-11 signed frieze transfer](https://github.com/eliottcassidy2000/math/commit/033e1df3ea2e2488998b602afd625df4d42d25e6). These distinguish a chart exception from the eventual shape rule.

```js
const W=[768,1280,14080,1408,12672,1584,11088,1848,7700,1540,5775,1925,4200,1575,1920,6720,1680,3465,2688,1792,2240,5040,5376,8960],A=4435200;
const gcd=(a,b)=>b?gcd(b,a%b):a;
function degree(a,b){
 let den=gcd(a,b);a/=den;b/=den;let d=0;
 for(let p=2;p<=Math.max(a,b);p++){
  let e=0;while(a%p===0){a/=p;e++;}while(b%p===0){b/=p;e--;}
  d=gcd(d,Math.abs(e));
 }
 return d;
}
let counts={};for(let i=0;i<W.length;i++)for(let j=i;j<W.length;j++){let d=degree(A,W[i]*W[j]);if(!counts[d])counts[d]=0;counts[d]++;}
if(Object.keys(counts).some(k=>![0,1,2,4].includes(Number(k)))||counts[4]!==1)throw Error("wall degrees");
for(let C=2;C<=6;C++){
 let b=null,s=Infinity;
 for(let x=1;x<=C;x++)for(let y=1;x*y<=C;y++){
  if(x===y||y===2*x)continue;
  const a=672*x**4,d=275*y**4,r=Math.max(a,d)/Math.min(a,d);
  if(r<s){s=r;b=[x,y];}
 }
 const wanted=C===2?"2,1":C<6?"1,3":"2,3"; if(String(b)!==wanted)throw Error([C,b]);
}
console.log(counts);
```
