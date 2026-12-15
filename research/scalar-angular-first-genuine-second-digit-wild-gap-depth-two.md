# The first genuinely second-digit angular invariant comes early in the reduced model

The [wild-fixed comparison](https://github.com/eliottcassidy2000/math/blob/5b350cbada8f87600e13fbd2d72ba12adf7c5b5a/research/weil_scalar_angular_fourier_wild_fixed_digit_gap.md) says the first nonzero fixed residue digit can occur before any actual integral angular lift. Here the question is finer: when does a fixed function first see a **second digit**, rather than merely read the base residue? For B=(Z/p²)^r, r≥2, and tame weight 1≤j≤p−2, the two sharp depths in cyclotomic uniformizer units are:
```
                              j=1                2≤j≤p−2
wild-fixed in residue         3p−2               2p+j−2
actual integral wild-fixed    p(j+p−1)           p(j+p−1)
```
For p=3 the depths are 7 versus 9, consistent with the cyclic stratum. For p=5 the three pairs are (13,25), (10,30), (11,35). In particular the cheapest visible second-digit function at p=5 has weight two, not weight one: it is the two-coordinate determinant after taking its tame component.

## Residue invariant proof

Write digits as x,y in F_p^r, so wild 1+pu sends (x,y) to (x,y+ux). The Newton weights of x and y are 1 and c=2p−1, respectively. Below 2c any function in the weighted filtration is uniquely a low-only function plus `Σ_i A_i(x)y_i`, in reduced digit polynomials. Wild invariance is exactly the functional identity `Σ_i x_i A_i(x)=0`.

Tame dilation sends x to a x and y to a y plus a function of x. Consequently the high coefficients for tame weight j have degree j−1 modulo p−1. Conversely, if these coefficients meet that condition and their dot product with x is zero, project the function to tame weight j by averaging with coefficients a^(−j). The projection restores the required tame eigencondition without changing the high coefficients; it remains wild-fixed and in the same filtration. Thus carries only change the low term and cannot eliminate the second-digit witness.

For j≥2 there are no eligible high coefficients before degree j−1. At that degree `x₁^(j−2)(x₁ y₂−x₂ y₁)` gives a nonzero syzygy. The dimension of the first second-digit space *modulo low-only functions* is
```
r * binom(r+j−2,j−1) − binom(r+j−1,j).
```
Indeed multiplication by x_i maps the r-tuples of degree j−1 forms onto all degree j forms, and reduction introduces no relation below degree p. At j=1, constant coefficients have no syzygy; the next allowed coefficient degree is p−1, where `(1−x₁^(p−1))y₁` already works. The domain consists of constants and degree p−1 forms. The image consists of all degree-one forms and the reduced degree-p monomials with at least two variables: each ordinary degree-p monomial is in the image, and its pure powers reduce to linear monomials. Thus the first second-digit quotient dimension is
```
r * (1+binom(r+p−2,p−1)) − binom(r+p−1,p).
```
Both thresholds lie strictly below 2c. The construction for j≥2 explicitly uses two coordinates; it is not claimed for the rank-one cyclic chart.

## Integral threshold

By the [weighted orbit transform](https://github.com/eliottcassidy2000/math/blob/877ea21d7eda40e68b046ec22bf1e75362fef343/research/scalar-angular-incidence-reciprocal-smith-duality.md), factor off the common Gauss scalar of valuation pj in the degree-p² cyclotomic uniformizer. After this, all order-p character rows depend only on x, and all primitive order-p² rows carry the factor p of valuation p(p−1). For any linear combination over the cyclotomic integer ring, if we divide by a smaller power of the uniformizer and take an integral residue, the primitive rows still vanish from that residue. Any resulting function depends only on x. At the threshold the lower bound is attained by the primitive row (1,0,…,0): after stripping its factor p, it reads η(y₁) when x₁=0 and reads zero otherwise. The true lift threshold is therefore pj+p(p−1), even if the input uses all other rows for cancellation.

The determinant and the one-coordinate gate exemplify different mechanisms: cross-coordinate syzygies produce the former; finite-field reduction x₁^p=x₁ produces the latter. The [scalar character square](https://github.com/eliottcassidy2000/math/blob/14c68c1ad334bf58711758770d42a6391ad5f2fb/research/project-zeros-scalar-character-lambda-ring-commuting-frobenius.md) also separates an interaction from individual coordinates; [the first-digit Smith atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/b09a7b6a614eec63cf4bc581e8439a1ac2455f66) distinguishes reduced data from its lifts; [the exact marked-support seam](https://github.com/eliottcassidy2000/math/blob/96dd069c7255a7fbdaf57c19fc238cd3c8d89687/research/scalar-angular-exact-support-all-quotient-depths.md) keeps the named observation rather than inferring it from invariant factors alone. The result is in the scalar Fourier model, not a Lean projective lift.

## Exact rank replay

This independently computes the coefficient-equation kernels by evaluation at every point of F_p^r.

```js
(()=>{
function bin(n,k){let r=1;for(let i=1;i<=k;i++)r=r*(n-i+1)/i;return r;}
function build(p,r,j){
 const vals=Array.from({length:p**r},(_,k)=>Array.from({length:r},()=>{let e=k%p;k=Math.floor(k/p);return e;}));
 const E=vals.filter(v=>{let n=v.reduce((a,b)=>a+b,0);return j===1?n===0||n===p-1:n===j-1;});
 const pw=(x,e)=>{let b=1;for(let i=0;i<e;i++)b=b*x%p;return b;};
 const columns=E.flatMap(e=>Array.from({length:r},(_,i)=>vals.map(x=>x[i]*x.reduce((a,z,k)=>a*pw(z,e[k])%p,1)%p)));
 const basis=new Map();
 for(const a of columns)for(let i=0;i<a.length;i++)if(a[i]){let b=basis.get(i);if(!b){let u=pw(a[i],p-2);for(let z=i;z<a.length;z++)a[z]=a[z]*u%p;basis.set(i,a);break;}let u=a[i];for(let z=i;z<a.length;z++)a[z]=(a[z]-u*b[z]+p*p)%p;}
 const expected=j===1?r*(1+bin(r+p-2,p-1))-bin(r+p-1,p):r*bin(r+j-2,j-1)-bin(r+j-1,j);
 if(columns.length-basis.size!==expected)throw Error([p,r,j,columns.length,basis.size,expected]);
 return expected;
}
for(const p of [3,5,7])for(let r=2;r<=3;r++)for(let j=1;j<=p-2;j++)build(p,r,j);
})()
```
