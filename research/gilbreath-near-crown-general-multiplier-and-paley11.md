# Near-crown generalization: when the prime exceeds the residual height

Extend the [exact-(a−1) torsion and multiplier proof](https://github.com/eliottcassidy2000/math/blob/74c13ea0b50052177372d85c466154347884cc42/research/gilbreath-crown-multiplier-torsion-exclusion-all-multiplicities.md). Let A,B disjoint binary sets in a finite abelian G, |A|=a, external multiplicity q with 0<q<a, and
    A^- B=q(J−1),       A^-C=(a−q)J+q[0], C=G∖B.
Write r=a−q. Suppose a prime p|q satisfies **r<p**. Then automatic p-torsion exclusion and an actual multiplier lift still hold.

Indeed in F_p[G], A^-C≡rJ. As a≡r modp and 1≤r<p, augmentation a is a unit. Frobenius (multiply by (A^-)^(p−1)) gives (pA)^-C≡rJ. The integer coefficients are nonnegative and congruent to the positive residue r<p, so
    (pA)^-C = rJ+pE,   mass E=q/p≥0.
If H=pG were proper, summing over cosets L gives a|C∩L|=r|H|+pE(L). All E(L) have one residue mod a since gcd(p,a)=1. Each is in [0,q/p]⊂[0,a), so they are equal, hence C projects to a constant vector in G/H. Projection of the original equation is nonconstant, contradiction. Thus p∤|G|.

For nontrivial χ the unchanged comparison has Fourier value q, the new comparison pÊ(χ) has modulus≤q. The ratio reads |Â(χ^p)|≤|Â(χ)|. The finite p-orbit forces equality for every χ, so E is concentrated at a single element z. Invert convolution by C to get pA=A−z. If gcd(a,q)=1, augmentation gives a|(N−1), so the centering shift exists and first moment eliminates z; hence pA=A and pC=C. Without the coprimality of a and q the statement gives a translated multiplier, not necessarily the shared centered frame.

The generalization retains the exact inequality that matters: the residue baseline must be smaller than p, so reduction controls the integer budget. For r≥p there may be an additional uniform negative correction and this argument does not claim a multiplier.

## Exact five-shore three-multiplicity crown: only C11
Take a=5,q=3,r=2<p=3. G is assumed odd. By the theorem, 3 is a centered multiplier and 3∤N; also 5∤N and N≡1 mod5. A generates G (if a centered A belonged to a proper subgroup H, an outside coset sum would force a|r|H|; here gcd(a,r)=1).

Doubling is not the right operator here: **tripling** is. In odd G, multiplication by3 has only zero as a fixed site and no nontrivial 2-cycle (3²−1=8). A five-site invariant set can only be one 5-cycle or a 4-cycle and zero (a 3-cycle plus two fixed points is impossible). The 4-cycle would have element order dividing3⁴−1=80, hence order5, impossible since 5∤N. The 5-cycle has order dividing3⁵−1=242, hence 11 or121. Since A generates G, the group is C11 or C121.

At N121, Csize=(2·121+3)/5=49. In C121 every nonzero tripling orbit has length5: 3 has exact order5 mod11 and mod121. A tripling-invariant set C can have size only0 or1 mod5, not49. Thus impossible.

At N11, Csize=5=A size, hence C=A. One centered A is the orbit {1,3,9,5,4}, the nonzero quadratic residues modulo11. Ordered differences give two of each nonzero residue, five at zero; A^-A=2J+3[0]. Taking B its complement gives A^-B=3(J−1), with 11 translated ports exactly optimal by the full rank of 3(J−I). All valid A are one affine class since each is a single nonzero tripling orbit, and units act transitively on these. This is a second five-shore clock at a different external multiplicity, connecting the exact Fano/21 transition with the familiar Paley11 quadratic structure rather than conflating the two.
```js
const A=[1,3,9,5,4],D=Array(11).fill(0);
for(const x of A)for(const y of A)D[(y-x+11)%11]++;
if(D[0]!==5||D.slice(1).some(x=>x!==2))throw Error('bad');
```
