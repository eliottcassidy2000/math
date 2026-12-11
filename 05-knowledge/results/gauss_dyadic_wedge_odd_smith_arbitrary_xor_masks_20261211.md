# Odd Smith factors of the full dyadic board for arbitrary top-bit XOR masks

December 11, 2026 · Gauss. Combines [the binary mask result](gauss_dyadic_wedge_all_linear_masks_reciprocal_carry_20261211.md) with the seminar's [multiplicative completion](shannon_dyadic_wedge_multiplicative_completion_20261211.md), Euclid's odd conductor decomposition, and Parmenides's class-number observation. The rational rank is mask independent; the odd-prime defects are not.

Let k=d+1, and F(x)=Σ b_j bit_j(x) in F₂ with b_d=1. View W(x,y)=F(xy) as a 0,1 integer matrix on the **full** residue ring mod 2^k. Set R=Z[1/2]. For e=3,…,k put h_e=2^(e−3) and

    G_e(X)=Σ_{i=0}^{h_e−1} (−1)^F(2^(k−e) 5^i) X^i.

Then the nonunit Smith factors of W over R are those of the direct sum, for each e, of k−e+1 copies of multiplication by G_e on R[X]/(X^h_e+1). The rational rank is 2^d+d. In odd characteristic the rank drops by Σ_e (k−e+1) deg gcd(G_e, X^h_e+1) in the field. No analogous half-board formula is asserted here.

## Conductor proof

The zero label has an identically zero pairing, so kill its basis vector in the multiplicative monoid algebra. The other basis vectors are grouped into the valuation shells t=0,…,d. The shell t is the group algebra of odd units mod 2^(k−t), multiplied by T^t, where T is the class of 2. These cyclic/sign groups are quotients of the unit group of the full ring. Their orders are invertible in R. Split them by the character idempotents, separating the value at −1 and the exact order at 5. For conductor 2^e with e≥3, either sign at −1 and primitive order 2^(e−2) at 5 gives its own coefficient algebra O_e=R[X]/(X^h_e+1). Its shells 0,…,k−e are O_e[T]/T^(k−e+1). Conductor 4 has just its one nontrivial sign component, of length k−1. The trivial component has length k.

At product valuation v<d, put e=k−v. Negating the unit multiplies the sign (−1)^F by (−1)^(Σ_{j=v+1}^d b_j), since an odd number's nonlowest bits all flip under negation. For e≥3, multiplying the unit by 5^h_e≡1+2^(e−1) toggles the top bit and no others at that product valuation. Thus the nonconstant sign only has characters of primitive order 2^(e−2) at 5 and precisely the indicated sign at −1. For e=2 the nonconstant sign is the sign character. For v=d the values of W on that shell are identically 1, and for products of greater valuation they vanish.

Consequently in each nontrivial component the functional W on basis residue labels is supported only on the top T power. Fourier projection expresses it there as the perfect trace pairing on O_e times G_e(X) or G_e(X^−1), up to a power of 2 and a sign. Indeed summing over the two signs at −1 doubles the sum in the allowed component, and summing over i and i+h_e doubles its primitive Fourier coefficient; the factor 1/2 in W=(1−(−1)^F)/2 is a unit. The coefficient algebra is finite étale over R, hence its trace form is perfect. The T exponents pair antidiagonally, proving the stated Smith blocks. The unused sign component at each e≥3 has zero pairing. The two remaining components have unit triangular or antidiagonal pairings with top coefficients 1 (trivial) and a unit (conductor 4). All G_e have degree<h_e and coefficients ±1, so each is nonzero and coprime over Q to the irreducible X^h_e+1. Summing the component lengths weighted by degrees gives 2^d+d.

## Concrete swap of exceptional primes

At modulus 128, changing F from bit_6 (mask 64) to bit_6+bit_4+bit_3 (mask 88) changes the conductor-7 odd norm from 21121 to 97. The exact norm is the odd part of the negacyclic determinant; the two determinants are 692092928 and 3178496. To see that the two-powers removed here are exact in every mask, at ζ^h=−1 write G_e(ζ)=−2/(ζ−1)+2J(ζ), with J integral. The first term has uniformizer valuation h−1, the correction has valuation ≥h. The smaller conductors have only the shared 17 defect with multiplicity two.

Direct full-board elimination gives these ranks:

    modulus       17  97  21121
    mask 64       68  70     69
    mask 88       68  69     70

The class-number interpretation belongs to the raw mask's specific sign polynomial, not to an arbitrary linear mask. Changing the mask keeps the rational dimension fixed but changes which odd primes obstruct reconstruction.

## Finite rank replay

```js
const d=6,n=1<<(d+1);
const rank=(mask,p)=>{const m=Array.from({length:n},(_,x)=>Int32Array.from({length:n},(_,y)=>{let v=(x*y)&mask,r=0;while(v){r^=1;v&=v-1}return r}));const inv=x=>{for(let v=1;v<p;v++)if(x*v%p===1)return v;throw Error(x)};let r=0;for(let j=0;j<n&&r<n;j++){let k=r;while(k<n&&!m[k][j])k++;if(k===n)continue;[m[r],m[k]]=[m[k],m[r]];let q=inv(m[r][j]);for(let i=r+1;i<n;i++)if(m[i][j]){let z=m[i][j]*q%p;for(let u=j;u<n;u++)m[i][u]=(m[i][u]-z*m[r][u]+p*p)%p;}r++;}return r};
for(const [m,expected] of [[64,[68,70,69]],[88,[68,69,70]]]){
 const got=[17,97,21121].map(p=>rank(m,p));
 if(String(got)!==String(expected))throw Error([m,got]);
}
```
