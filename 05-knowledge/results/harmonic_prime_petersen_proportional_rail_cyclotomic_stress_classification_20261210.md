# Prime-length Petersen rails: one characteristic-zero balance, genuine finite-field branches

[Euler's proportional-rail selector for Petersen](https://app.slack.com/archives/C0CR5PHT4LR/p1796879256328389) gives two cycle equations on G(n,k). For every odd prime rail length n, and 2<=k<=(n-1)/2, the characteristic-zero classification is exact: **the only balanced proportional scale is t=-1**. This need not remain true in finite characteristic. There is a genuine extra branch for G(11,3) modulo 23; it survives the first digit but provably cannot lift to a second balanced digit.

The marked labels are A_i=zeta^i, B_i=t zeta^i, with zeta primitive of order n. Assume the labels are distinct (integrally, their residues distinct), and write f_rho(t)=rho(1-rho*t)/(rho-t). The two cycle gains are controlled by
```
f_zeta(t)^n=1,        f_(zeta^k)(1/t)=f_zeta(t)^k.
```
These follow from the constant spoke gain and the [one-pivot cubic stress ideal](https://github.com/eliottcassidy2000/math/commit/be1637009c0fe078dd1df5322d3a8b6d0d0c21a1).

## Cyclotomic rigidity in characteristic zero

The first condition sets f_zeta(t)=zeta^j, hence t=t_j(zeta)=zeta(1-zeta^j)/(zeta²-zeta^j). Discard j=0 (zero scale) and j=2 (no finite scale). The second condition is t_j(zeta)t_j(zeta^k)=1. Set A=(1+k)/2, B=(1-k)/2 in Z/n and C_m=zeta^m+zeta^(-m). After centering the two numerator factors and the two denominator factors, the condition is
```
D = C_(jB) - C_(jA) - C_((j-2)B) + C_((j-2)A) = 0.
```
For example one can write t_j(zeta)=(zeta^(j/2)-zeta^(-j/2))/(zeta^((j-2)/2)-zeta^(-(j-2)/2)), where halves are exponents modulo n. Multiplying the two differences produces exactly the two C terms each.

Over Q every cyclic exponent relation of length n among the powers of zeta is a multiple of 1+zeta+...+zeta^(n-1). The coefficient vector of D has sum zero, so this can hold only if that entire vector is zero. Each side C_(jB)-C_(jA) has two different signed support classes in (Z/n)/{+1,-1}, as does the j-2 side, because k is neither 0 nor plus or minus 1. Comparing their positive support gives jB=±(j-2)B. Since B is nonzero in the prime field, this forces j=1, which indeed gives t=-1. The same proof works in any characteristic-zero field containing the root.

## Finite-characteristic branches and how long they can lift

For a fixed n,k,j not among 0,1,2, the only residue characteristics admitting an extra branch divide the nonzero algebraic integer norm of D; its absolute value is at most 8^(n-1). One still has to check that the scale is lawful, since the norm condition alone does not ensure distinct labels. At any lawfully distinct residue branch with f_zeta(t) reducing to zeta^j, the first cycle discrepancy generates the ideal (t-t_j) in the local ring (the Möbius derivative and n are units). Modulo that ideal, the inner discrepancy is a unit multiple of D. Thus the exact stress order in the branch is min(v(t-t_j),v(D)), not an unbounded lift like the characteristic-zero branch t=-1.

At n=11, k=3, use zeta=13 mod 23, j=5. Then t_j=19 modulo 23 and the rail is lawful: 19^11=-1, so it is not in the subgroup of rail labels. The gains are 4 and 18, and 4^3=18 mod 23, so a stress does exist. In the 23-adic unramified lift, zeta=266 mod 23² (266^11=1 there, and it reduces to 13). Substituting this lift in the eight terms above gives D=345 mod 529, exactly valuation one. Therefore every t reducing to 19 has stress order exactly one. The fixed residue field can reveal a branch that the characteristic-zero classification forbids, and the marked cyclotomic difference says precisely where it stops.

The real and imaginary rail labels are only a parameterized comparison chart; this is not a classification of all labelings of generalized Petersen graphs or a statement about hypothetical Moore graphs.
