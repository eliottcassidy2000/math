# Quartic and septic shell reads are exact dyadic coordinates

The [six-read theorem](https://github.com/eliottcassidy2000/math/blob/c9bb41338cead1a10a6227bf48ca47086ed3366f/research/krawtchouk-six-fixed-complement-pair-one-error-shell-reads.md) uses weights 4 and 7 in its final square-dimensional case. There is a stronger local fact: **each ratio test separately is injective on squared addresses, with an exact dyadic precision loss**. No simultaneous quartic and septic ratio obstruction is needed for that step.

Let m ≡ 1 (mod 8) and put U=u² for an odd address u. Normalize P_r=r!K_r. Set Q(U)=P_4(u) and R(U)=P_7(u)/u. The three-term recurrence gives
```
Q(U)=U²−(6m−8)U+3m(m−2)
R(U)=U³−(21m−70)U²+(105m²−630m+784)U−C_m,
C_m=105m³−840m²+1764m−720.
```
For any distinct U,V ∈ 1+8Z₂:
```
v₂(Q(U)−Q(V)) = v₂(U−V)+2,
v₂(R(U)−R(V)) = v₂(U−V)+3.
```
The quartic secant factor U+V−6m+8 is 4 mod 8. For the septic, write H=U+V. The secant factor is H²−UV−(21m−70)H+105m²−630m+784. Mod 16, each of U,V,m is 1 or 9. Write D=U+V−2 mod 16, so D is 0 or 8 and UV=1+D. Then H²=4, 105m²−630m+784=3, 21m−70 is either 15 or 7. In both cases this factor is 8 mod 16.

Consequently the normalized coordinate maps
```
z ↦ (Q(1+8z)−Q(1))/32,
z ↦ (R(1+8z)−R(1))/64
```
are bijective isometries of Z₂. At each precision, distinct input classes have distinct outputs, hence every output class occurs. The inverses are obtained by trying the two lifts of the previous digit and keeping the matching one. The 5- and 6-bit losses on z before normalization are exact, not bounds.

## What this contributes to the six-read bank

Use (0,1,4,7,m−1,m) on a triangular dimension m≥10 with m≡1 mod 8. On two shells with the same complement sign, equality of the two constant reads reduces equality at the quartic to equality of |u|. Equality of the two linear reads reduces equality at the septic to equality of |u| even when amplitudes differ. Distinct reflected odd addresses have opposite complement signs, so neither case can collide in both interior probes. For opposite complement signs the only two-disagreement cases in the four exterior probes are reflected addresses with equal or opposite amplitude. The [quartic classification](https://github.com/eliottcassidy2000/math/blob/378815c3e28be43b37169393d5e0720f3027797c/research/krawtchouk-quartic-triangular-shell-unique-five-blind-slots.md) and [septic classification](https://github.com/eliottcassidy2000/math/blob/783f2322262d19125726f205057606c1c5cee3cf/research/krawtchouk-triangular-shell-six-seven-rigidity.md) supply the nonzero interior response. Thus the same bank works on this entire odd octal class, not only when both discriminants are square. The odd sign still needs a marked report; it is intentionally absent from the squared-address decoder.

Both ratios Q=P₄/P₀ and R=P₇/P₁ cancel the very same signed amplitude, provided the ratios have first been formed exactly (or the corresponding denominators are dyadic units). This is the odd multiplication-table wedge principle in an exact probe model: angle/reflection is one register, and the square of an odd coordinate is the other. In particular this is not recovery from two uncalibrated reports with unrelated amplitudes, nor a claim about the prime-2 wall.

```js
let checks=0;
const mod=x=>(x%16+16)%16;
for(const m of [1,9])for(let u=1;u<16;u+=2)for(let v=1;v<16;v+=2){
 const U=u*u,V=v*v,H=U+V;
 if(mod(H*H-U*V-(21*m-70)*H+105*m*m-630*m+784)!==8)
   throw Error("bad second-lift residue");
 checks++;
}
console.log({checks});
```
