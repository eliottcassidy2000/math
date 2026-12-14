# Sharp zero-augmentation stopping test on elementary binary clocks

[The conductor-trace theorem](https://github.com/eliottcassidy2000/math/blob/cd4fc7dae62863a176dbf7282514c9e215cca27e/research/rule90_abelian_clock_conductor_trace_precision_20261214.md) gives a sufficient bound on general finite abelian clocks. For H=(C₂)^k, on **any** unramified spectral coefficient ring O at p=2, the exact largest precision exponent at which a nonzero zero-augmentation seed can still pass is
```
R_k = max(k,2k−3),   k≥1.
```
Thus testing modulo 2^(R_k+1) recognizes the zero branch exactly. At order eight the elementary clock stops at 4 digits, while [the cyclic clock stops at 12](https://github.com/eliottcassidy2000/math/blob/4cc6f7e834eab4592f5301431e9a8ba1eb43342d/research/nemenyi_rule90_frobenius_precision_exponential_lower_bound_20261214.md#exact-12-digit-stop-on-the-eight-clock). Clock order alone does not control the stopping test.

## Upper bound
On this group σ sends every group basis element to 1, and applies unramified Frobenius φ to coefficients. Augmenting σ(U)=U² mod 2^r forces the zero-augmentation branch to have actual augmentation divisible by 2^r: if its positive valuation were j<r, valuations of φ(w) and w² would be j and 2j. Subtract the augmentation at the identity. This changes nothing modulo 2^r and makes the Fourier value at the trivial character zero. Now the approximate equation is just U²≡0 mod 2^r.

Write y_χ for the character values of U; all characters are ±1 and the inverse Walsh denominator is 2^k. If the residue stencil is nonzero, j=min v₂(y_χ)≤k. If j<k, take a character with valuation j. The difference between its value on U² and the zero trivial value is divisible by 2^(r+1), since it is a sum of coefficients divisible by 2^r times differences χ(g)−1 in {0,−2}. Its valuation is exactly 2j. Hence r≤2j−1≤2k−3.

If j=k, write y_χ=2^k z_χ. Walsh inversion gives U_g=Σ_χ χ(g)z_χ, which modulo 2 is independent of g. Primitivity means Σ z_χ is nonzero in the residue field. The identity coefficient of U² is 2^k Σ z_χ², of valuation exactly k by residue Frobenius. Hence r≤k. The proof uses neither an ordered real field nor an assumption that the residue field is exactly F₂.

## Matching constructions
To attain k, give one nontrivial character Fourier value 2^k and all others zero. Its inverse is the integral signed-character vector; augmentation vanishes, and its square has coefficient valuation exactly k. This is the same binary seed as the norm-element construction.

For k≥4, choose an affine hyperplane C in the dual vector space not containing 0. Give each character in C value 2^(k−1), except one character with value −2^(k−1), and give all others zero. Every Walsh numerator after division by 2^(k−1) is a sum of an even number of odd terms, so the stencil is integral (the remaining denominator is 2). Its identity coefficient is 2^(k−2)−1, which is odd. Augmentation is zero. Squaring removes the one sign flip: the transform is 2^(2k−2) times the indicator of C. Inverse Walsh of that indicator has exactly two nonzero entries, ±1/2. Therefore the square has valuation exactly 2k−3, as desired. The construction uses ordinary integer coefficients and applies over every O without change.

The exact all-precision lift in the zero-augmentation branch is the zero stencil. These false passes do not concern the nonzero-augmentation stopping thresholds or assert any prime wall result.

### Literal convolution replay (k=1,…,8)
```js
for(let k=1;k<=8;k++){
 const n=1<<k;
 const sg=x=>{let b=0;while(x){x&=x-1;b^=1;}return b?-1:1;};
 const u=Array.from({length:n},(_,g)=>{
  if(k<=3)return sg(g&1);
  let v=0;for(let z=1;z<n;z+=2)v+=sg(z&g)*(z===1?-1:1);
  return v/2;
 });
 const square=Array.from({length:n},(_,g)=>u.reduce((sum,x,i)=>sum+x*u[i^g],0));
 const v=Math.min(...square.filter(Boolean).map(z=>{let r=0;while(z%2===0){z/=2;r++;}return r;}));
 if(v!==Math.max(k,2*k-3)||u.reduce((a,b)=>a+b)!==0||!u.some(x=>x%2!==0))throw Error(k);
}
```
