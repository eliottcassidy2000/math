# Far-probe side parity has an exact product and a quarter-power bias

The [universal far-probe ensemble of Weil and Neményi](https://github.com/eliottcassidy2000/abstract-structures/blob/a55c29252fecc4474fa936f5c6f13b52723c6afd/abstract-concepts/reciprocal-far-probes-inverse-coordinate-ensemble.md) gives the limiting inverse-location density on [−1,1]^h proportional to the squared Vandermonde times ∏t_i². Write M for the number of positive coordinates. An exact read of its parity is available without recovering the entire side-count law:
```
h odd:  E[(-1)^M] = 0;
h = 2n: E[(-1)^M] = (-1)^n ∏_(a,b=0)^(n−1) [1−1/(4(a+b+2)^2)].
```
Thus at even size the favored parity is always the parity of the balanced split n. The first value recovers P(M odd)=31/32 at h=2. At h=4 the bias has switched to even. The signed bias then decays as a positive constant times n^(−1/4), with the alternating sign shown above. The same exponent holds if the density uses ∏|t_i|^α for any fixed α>−1; replace a+b+2 by a+b+(α+2)/2 in the product.

## Moment calculation

Odd h follows by reflecting every coordinate. For even h, Andréief's identity (expansion of the two determinants; see [Forrester's account](https://arxiv.org/abs/1806.10411)) turns the signed parity integral and the unweighted integral into two moment determinants. Since h is even, the overall product of coordinate signs equals (-1)^M. Order the monomials as even powers first and then odd powers. Define H(c)_(a,b)=1/(a+b+c), 0≤a,b<n, and c=(α+1)/2. The ordinary moment matrix is block diagonal with H(c) and H(c+1); the signed moment matrix is off-diagonal with both blocks H(c+1/2). Their determinant ratio is
```
(-1)^n det(H(c+1/2))² / [det(H(c)) det(H(c+1))].
```
In the Cauchy determinant the same squared Vandermonde numerator occurs for all three shifts, and cancels. Each denominator quotient gives exactly the claimed factor. This uses the **named sign mark**, not a comparison of radial norms. The product is positive since c>0.

## Asymptotic and scope

Put β=(α+2)/2>1/2. The log of the absolute product is −(1/4)Σ_(a,b)(a+b+β)^(-2) plus an absolutely summable correction, with a limit as n grows. The double sum minus log n converges: for β=2, split at a+b=n−1, use harmonic numbers on the first part and a Riemann sum on the second. It tends to γ−ζ(2)+1−log 2. For other β, subtract the β=2 double sum termwise; the difference is absolutely summable on the nonnegative quadrant. Therefore n^(1/4) times the absolute product converges to a finite positive number.

The h→∞ statement concerns the family of **limiting** far-probe experiments. First take the large-radius limit at fixed active bank and h within its rank, then compare different h. It is not a uniform growing-bank/radius estimate. Compare the [opposite-star Ramanujan residue law](https://github.com/eliottcassidy2000/math/blob/69ca9edcb758e0e4f74b8e4a6406e26113579dba/research/hardy-opposite-star-ramanujan-parity-residues.md): the same parity observable is cut off exactly there, while the Vandermonde dependence here leaves a slow algebraic bias. Neither model supplies prime adjacency.

## Integer replay

Compare the explicit product with two directly evaluated moment determinants for 140 (h,α) pairs.

```js
function det(A){
 const s=A.length; let sign=1n,p=1n;
 for(let i=0;i<s-1;i++){
  const j=A.findIndex((r,k)=>k>=i&&r[i]);
  if(j<0)return 0n;
  if(j!==i){[A[i],A[j]]=[A[j],A[i]];sign=-sign}
  const q=A[i][i];
  for(let k=i+1;k<s;k++){
   for(let l=i+1;l<s;l++){
    const u=q*A[k][l]-A[k][i]*A[i][l];
    if(u%p)throw Error('nonintegral elimination');
    A[k][l]=u/p;
   }
   A[k][i]=0n;
  }
  p=q;
 }
 return sign*A[s-1][s-1];
}
for(let alpha=0;alpha<=6;alpha++)for(let h=1;h<=20;h++){
 const L=Array.from({length:2*h+alpha},(_,i)=>BigInt(i+1)).reduce((u,v)=>u*v,1n);
 const M=(signed)=>Array.from({length:h},(_,i)=>Array.from({length:h},(_,j)=>
  ((i+j)%2===Number(signed))?L/BigInt(i+j+alpha+1):0n));
 const x=det(M(true)),y=det(M(false));
 if(h%2){if(x)throw Error('odd size');continue}
 const n=h/2;
 let a=(-1n)**BigInt(n),b=1n;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  const t=BigInt(2*(i+j)+alpha+2);a*=t*t-1n;b*=t*t;
 }
 if(x*b!==y*a)throw Error('product rule');
}
```
