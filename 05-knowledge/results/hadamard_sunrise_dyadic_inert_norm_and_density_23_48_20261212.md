# At 2 the balanced sunrise disk has an inert norm and an odd depth

The exact ternary coordinates have a dyadic counterpart. First, for **every** pair of odd unit ratios b=1+x,c=1+y, put m=min(v₂(x),v₂(y))≥1. If x,y are not both zero,
```
 v₂(T−9)=2m+1.
```
Indeed
```
 (1+x)(1+y)(T−9)=2(x²−xy+y²)+xy(x+y).
```
After dividing by 2^(2m+1), the quadratic term is 1 mod 2 because the reduction of (x/2^m,y/2^m) is nonzero. The cubic vanishes mod 2 for m≥2, and also for m=1 because XY(X+Y) is always even. This proof has no ternary restriction on T.

**Density consequence.** The [dyadic slot screen](https://github.com/eliottcassidy2000/math/blob/074f75ede7617f357b5dcff68150e16453075d3e/05-knowledge/results/kaczynski_cyclic_palette_transfer_prime_power_heisenberg_and_sunrise_parity_20261212.md#a-dyadic-norm-check-and-a-corrected-composite-orientation) gives excluded density 7/16 and says that any remaining inhabited T≡1 mod4 must have all six slots odd and T≡9 mod16. Thus the ratio rule excludes **every** remaining such integer with v₂(T−9) even, a disjoint set of density 1/24, without the [3-adic exception](https://github.com/eliottcassidy2000/math/blob/23e12a61f19081c4610e0fa3d4843182a5359670/05-knowledge/results/kaczynski_sunrise_ramified_three_adic_lift_counts_20261212.md). The resulting excluded lower density is 7/16+1/24=23/48. This is a necessary-condition sieve, not an exact natural density.

## Exact deep norm disk

Fix k≥4 and let b,c range independently over 1+2^k Z₂. Write t=√c with t∈1+2^(k−1) Z₂, the unique root in that ball. The same completion that works at 3 reads
```
 U=(b−t) sqrt((1+t^(−2))/(2b)),
 V=(t−1) sqrt((1+(t−1)²/(6t))/t),
 T−9=2(U²+3V²).
```
Both square-root arguments are 1 mod 8; choose roots 1 mod 4. The change maps onto precisely the lattice
```
 U,V∈2^(k−1)Z₂,      U+V≡0 mod 2^k.
```
For proof, write t=1+2^(k−1)z. The map V/2^(k−1) is z plus an integral analytic correction with all coefficients even, hence a bijection. For fixed t, write b=1+2^k w. The map (U+(t−1))/2^k is w plus a function of t and a correction in w with even coefficients, so is also a bijection. This last divisibility follows directly by differentiating the square-root factor in b, or by the binomial series since b shifts in 2^k: a change at w-digit l changes that factor by at most 2^(k+l−1), and its contribution is multiplied by b−t divisible by 2^(k−1). The additive constant is integral because the square root is 1 mod 4. Therefore at fixed V, U runs through the single congruence class −V mod 2^k.

Let π=√−3 and θ=(1+π)/2. The displayed lattice is exactly U+πV∈2^k O with O=Z₂[θ], since U+πV=(U−V)+2θV and θ satisfies X²−X+1, irreducible mod 2. Thus O is unramified quadratic and T−9 is twice its norm. The exact attainable heights are 9 and every T with v₂(T−9)=2k+1+2j, j≥0, with arbitrary odd leading unit. For the unit assertion, lift the norm one digit at a time: N(1+2^n(a+bθ))≡1+2^n(2a+b) mod 2^(n+1) for n≥1, so either next digit is possible. Compare 3, where ramification instead allows both depths and restricts the leading unit.

```js
const v=x=>{let n=0;while(x%2===0){x/=2;n++}return n};
for(let x=0;x<=100;x+=2)for(let y=0;y<=100;y+=2){
 if(!x&&!y)continue;
 const P=2*(x*x-x*y+y*y)+x*y*(x+y);
 const m=Math.min(x?v(x):Infinity,y?v(y):Infinity);
 if(v(P)!==2*m+1)throw Error([x,y,P]);
}
console.log("every nonzero even difference pair through 100 passes");
```
