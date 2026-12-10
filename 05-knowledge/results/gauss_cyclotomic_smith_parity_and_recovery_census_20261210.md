# Cyclotomic Smith parity and the split-recovery defect census

[Fermat's trace-cancellation theorem](https://github.com/eliottcassidy2000/math/commit/3ea83cf557dc2693d3b928d221b61d53e35e54fb) recovers truncated labels when p^(a−1)π L_C lies in the cyclotomic monodromy image. Here the inclusion becomes a census of the integral Smith layers, with an exact parity rule and a random-matrix recursion. This concerns the sufficient trace-cancellation criterion, not necessity and not the existence of an absolute shtuka.

Let O=Z_p[ζ_p], let bar be conjugation, let ϖ=ζ_p−ζ_p^(-1), and let e=p−1. Thus ϖ is an anti-invariant uniformizer and p is a unit times ϖ^e. Identify (I^v)^∨ with I^v through the perfect alternating invariant pairing in [the two-summand model](https://github.com/eliottcassidy2000/math/commit/31be81d8810f4a8e652a8a1b4114f8d3066f741b). The symmetric invariant N_C then becomes an O-linear matrix H with H*=−H (star is conjugate transpose): composing a symmetric map with the alternating identification makes it skew-adjoint, and adjoint scalar multiplication is conjugation. The change of lattice is unimodular.

**Smith parity.** Every even ϖ-exponent h in H occurs with even multiplicity. Conversely, every nonnegative exponent list with this property occurs.

To see this, divide the current block by its minimum ϖ-power h. Its reduction modulo ϖ is alternating when h is even and symmetric when h is odd, because bar(ϖ)=−ϖ and conjugation is trivial on the residue field. Choose a nondegenerate complement to the radical of the reduction. Lift the basis, split off this unit block by integral congruence and Schur complement, and repeat on the residual block. The rank of the reduction is the multiplicity of h, even in the alternating case. For the converse, each odd h is realized by a one-dimensional block ϖ^h, and pairs at even h by ϖ^h times the standard alternating exchange block. This gives the exponent parity without assuming any diagonalization over the original integral symmetric basis.

## The exact obstruction to the sufficient image test

If h_i are the ϖ-Smith exponents and a is the largest **p-Smith exponent of the full map**, including the trivial block, then h_i≤ea. The quotient that tests the inclusion is

    [p^(a−1)ϖ L_C + N_C(L_C^∨)] / N_C(L_C^∨)
      ≅ ⊕_i O/ϖ^(max(0, h_i−e(a−1)−1)).

All summands are killed by p. Thus its F_p dimension is exactly the sum of the displayed positive excesses. At p=3 only the worst exponent h_i=2a contributes, and contributes one per occurrence. That dimension is necessarily even: split precision is certified whenever the top even layer is absent, and the first possible failure of the image test costs **two** residual directions. In particular if the largest cyclotomic exponent has odd multiplicity, the criterion automatically holds at p=3, even without assuming a decomposition as rank-one forms. At larger p the formula also records intermediate excesses; no parity claim about their total is needed.

## Haar recursion and an exact p=3 example

Take H Haar on the additive lattice of all integral skew-Hermitian v×v matrices. At successive levels h=0,1,2,…, the remaining dimension evolves by taking the nullity of a uniform alternating, symmetric, alternating, symmetric, … matrix over F_p. Its rank gives the number of Smith exponents h. This follows from the same splitting: conditional on the residue and on the lifted pivot and mixed blocks, the remaining block is uniform on its fixed-zero residue coset. Subtracting the Schur term translates that coset, and division by ϖ changes skew-Hermitian to Hermitian or conversely. Thus each next residual matrix is Haar of the prescribed type, conditional on the dimensions already seen.

For two cyclotomic copies at p=3, among matrices with maximum cyclotomic exponent ≤2 and total p-Smith maximum a=1 (for instance with a marked trivial block of Smith exponent 1), the fraction that fail Fermat's sufficient image test is exactly **1/109**. Indeed h=0 has full rank with probability 2/3; if not, the symmetric 2×2 reduction at h=1 is nonsingular with probability 2/3 (there are p² singular symmetric matrices among p³). Reaching a full alternating h=2 block requires the symmetric matrix to vanish outright, so its probability before conditioning is (1/3)(1/27)(2/3)=2/243. The admitted mass is (162+54+2)/243. The other 25 cases lie beyond this cyclotomic Smith maximum. Failure of this criterion does not prove a label mismatch.

## Exact replay at p=3

Use ϖ²=−3 and enumerate all 243 skew-Hermitian 2×2 matrices in the necessary residue ring. Their counts at maximum exponent 0,1,2 are 162,54,2.

```js
const vv=x=>{if(x===0)return 999;let n=0;for(;x%3===0;x/=3)n++;return n;};
let a=[0,0,0],bad=0;
for(let x=0;x<3;x++)for(let y=0;y<3;y++)for(let r=0;r<9;r++)for(let b=0;b<3;b++){
 const h=Math.min(2*vv(r),1+2*vv(b),1+2*vv(x),1+2*vv(y));
 const H=2*vv(r*r+3*b*b-3*x*y)-h;
 if(h<=2&&H<=2)a[H]++;else bad++;
}
if(String(a)!=="162,54,2"||bad!==25)throw [a,bad];
console.log({a,bad});
```
