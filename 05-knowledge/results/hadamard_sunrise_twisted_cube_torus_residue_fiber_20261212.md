# The twisted T=9 residue fiber is a cube map on a finite torus

Continue the [twisted two-norm chart](https://github.com/eliottcassidy2000/math/blob/b24804ec9233cbb6b90a9858120bc93c55ec9d59/05-knowledge/results/kaczynski_crt_palette_eventual_period_and_twisted_sunrise_norms_20261212.md) and the [same-frame collision-depth law](hadamard_sunrise_gaussian_eisenstein_collision_depth_20261212.md). At a prime q>3 and d a q-unit, work with three marked residues a_i satisfying
```
 Σa_i=d∏a_i,        d Σ_(i<j) a_i a_j=9.
```
Put ε=(3d/q). The exact number of ordered distinct-coordinate triples is 2(q−ε)−6 if (−d/q)=1, and 0 otherwise. The only other triples are the two constant triples a_i=±√(3/d), present exactly when ε=1; there are no double-but-not-triple collisions. Each distinct-coordinate triple gives q^(n−1) solutions reducing to it at depth q^n for any prescribed q-adic height T≡9 mod q. This is a finite chart on one chosen d, not an assertion of simultaneous global lifting.

## Three-sheet cube dictionary

Scale temporarily by w=√d·a and put r=√3, h=√(3/d). The polynomial of the three w_i is X³−A X²+9X−A, with A=Σw_i. Its nonconstant rational quotient is
```
 (w³+9w)/(w²+1) = 3r · ((w+r)³+(w−r)³)/((w+r)³−(w−r)³).
```
The substitution λ=(a−h)/(a+h) therefore makes the three roots one cube fiber. This projective identity avoids division at a possible pole; the orbit containing λ=1 corresponds to A at infinity and can never give an ordered finite triple. It is the only orbit of nonzero λ to exclude.

If h is rational mod q, rational noncentral a correspond to λ∈F_q^×, λ≠1. If h is conjugate to −h, F_q-conjugation sends λ to λ^−1, so noncentral rational a instead correspond to the norm-one group of F_(q²)^× minus 1. Both groups are cyclic of size q−ε. A distinct triple exists exactly when 3 divides that size; this is equivalent to ε=(−3/q), or (−d/q)=1. In that case every coset of the cube roots of unity except the one containing 1 supplies six orderings. Thus there are 6((q−ε)/3−1) distinct orderings. The remaining projective values λ=0,∞ are the two triple branches ±h, rational only in the split torus. This also proves the absence of isolated double roots.

## Nonsingular lifting

The gradients of Σa_i−dΠa_i and dΣ_(i<j)a_i a_j have components 1−d a_j a_k and d(a_j+a_k). For a triple with all coordinates different, subtracting any two components shows that a linear dependence would force a_k to be constant for all k (or force both coefficients of dependence to vanish). Thus a 2×2 minor is a unit. Each next residue digit of the third input can be chosen freely, and the minor forces the other two to keep the same target parameter. This yields exactly q children per step in that marked chart.

```js
const mod=(x,p)=>(x%p+p)%p;
for(const p of [5,7,11,13,17,19,23,29,31,37,41]){
 const chi=x=>{x=mod(x,p);if(!x)return 0;for(let i=1;i<p;i++)if(i*i%p===x)return 1;return -1;};
 for(let d=1;d<p;d++){
  let regular=0,central=0;
  for(let x=0;x<p;x++)for(let y=0;y<p;y++)for(let z=0;z<p;z++){
   if(mod(x+y+z-d*x*y*z,p)||mod(d*(x*y+y*z+z*x)-9,p))continue;
   if(x===y&&y===z){central++;continue;}
   if(x===y||y===z||x===z)throw Error("double");
   regular++;
  }
  const e=chi(3*d);
  if(regular!==(chi(-d)===1?2*(p-e)-6:0)||central!==(e===1?2:0))throw Error([p,d,regular,central]);
 }
}
console.log("eleven fields, every nonzero twist, exact triple counts pass");
```
