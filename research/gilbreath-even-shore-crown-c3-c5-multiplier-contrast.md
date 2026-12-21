# Even-shore contrast: prime-to-multiplicity 4 and 6 layer

For the odd-shore exact-(a−1) crown the numerical multiplier2 is available automatically because G is odd and 2|a−1; it forced the complementary set to equal the shore. An even shore has no such universal doubling multiplier. Nevertheless the nonnegative Frobenius-defect proof works for any prime p|(a−1) **provided p∤|G|**, for arbitrary a. In a centered frame pD=D and pC=C. If p divides the point-group order, the character map χ↦χ^p is not a permutation, so this exact argument does not apply. This is a real distinction between odd and even shore models.

## Two small prime-to-multiplicity cases
Let G be odd abelian and A^-B=(a−1)(J−1), C=G∖B, with binary disjoint A,B.

**a=4, gcd(3,|G|)=1.** Multiplier3 has no nonzero one- or two-cycle on an odd group. A is either an orbit of length4 (order5; then A generates C5 and |C|=2<4), or a length3 orbit plus fixed zero (generator order13). Only C13 remains, C=A, and {0,1,3,9} is a difference set after choosing the scale. It is unique up to affine equivalence. (The three nonzero sites are the orbit of1 under3.)

**a=6, gcd(5,|G|)=1.** Here |G|≡1 mod6 excludes 3-torsion as well. Multiplier5 has unique zero fixed point and no nonzero two-cycle. Six sites split as 6, 5+1, or3+3.
- Six-cycle: order7 or217. C7 gives Csize2<6. On C217 project to C31; the six-cycle becomes two copies of a three-orbit. The required nontrivial Fourier value 5/(2η) cannot be integral: otherwise 2 times an algebraic integer would equal5.
- Five-cycle plus zero: order11,71,781, only781 is1 mod6. Project C11; the orbit is quadratic-residue size5 plus zero, whose Fourier value has trace1,norm3. Required trace5/3 is impossible.
- Two three-cycles: G=C31 or C31². On C31² project to isolate one orbit, so A_proj=3[0]+{1,5,25}. Required C_proj must be an integer vector in [0,31] with A_proj^-C_proj=31J+5[0]. Solving the invertible convolution mod1009 gives the zero coordinate844, impossible. On C31, Csize6 forces C=A. Among all 45 pairs of three-cycles there are ten difference sets, one affine class, e.g. {1,5,25,11,24,27}.

Thus the prime-to-multiplicity 4,6 shores force clocks13,31: the odd plane orders3,5, sitting between the even plane orders2,4,8. The group-divisible-by-multiplier cases are NOT excluded by this theorem.

```js
for(const [N,A] of [[13,[0,1,3,9]],[31,[1,5,25,11,24,27]]]){
 let d=Array(N).fill(0);for(let x of A)for(let y of A)d[(y-x+N)%N]++;
 if(d[0]!==A.length||d.slice(1).some(x=>x!==1))throw Error('bad');
}
```
This is a distinct parity mechanism, rather than a claim that all even crowns are planar difference sets.
