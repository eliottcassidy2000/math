# Keeping both signed lifts kills the extra odd torsion but not the two-primary residue

The [adjacent-bit product/cubic prime stencils](https://github.com/eliottcassidy2000/math/blob/6e2c18a020d327123e9e8d81ecc3ac8c6af3638d/research/gilbreath_two_bit_minimal_stencil_rigidity_and_consecutive_prime_replay_20261214.md) have different individual integer cokernels, classified by [Hardy](https://github.com/eliottcassidy2000/math/blob/294dc756e94db20aa4a88191e9e2368db3a7d59c/research/hardy_gilbreath_two_bit_signed_clock_global_smith_20261214.md). Here **keep both marked transfers**. Their shared quotient is different from either modulus-specific rank or either cokernel on its own. This is an integer calculation on a marked clock, not ordinary Hamilton counts, actual-prime descent, or a shtuka construction.

## Joint adjacent-bit clock

On a length-n clock, split the step-a permutation into g=gcd(n,a) orbits, each of length m=n/g. On an orbit use R=Z[x]/(x^m−1), where x is the step-a shift. Let t=x−1. Up to units the two stencils at depth 3a are P=t²(t+2) and C=t³. Their images together generate the ideal (2t²,t³), so the common quotient, multiplicatively, is

    R/(P,C) = Z[t]/(2t²,t³,(1+t)^m−1).

Free constant term survives. In the span of t,t² the relations are

    2t²=0,  m t+binom(m,2)t²=0,  m t²=0.

Therefore the per-orbit common quotient is:

| Orbit length | Common quotient |
|---|---|
| m odd | Z ⊕ Z/m |
| m divisible by 4 | Z ⊕ Z/2 ⊕ Z/m |
| m equal to 2 mod 4 | Z ⊕ Z/(2m) |

When m is odd the first and third relations kill t². When m is even, binom(m,2) is odd exactly when m is 2 mod 4; in that case the second relation identifies t² with mt and gives the single cyclic factor. For m divisible by 4 it gives independent m-torsion and 2-torsion.

This is the cokernel of the horizontal map [P C]. The vertical simultaneous read mapping z to (Pz,Cz) has the same nonunit Smith factors: transposition turns the vertical map into the horizontal map with inverse shifts, and replacing x by x⁻¹ changes each polynomial only by a unit multiplier. Its free rank has an extra m on each orbit, as required for its larger codomain. Thus on the actual-prime depth-six 9-clock the common torsion is Z/9, not the cubic's (Z/9)². On the four-clock (two step-two orbits of length two), the joint torsion is (Z/4)² despite the product alone being zero. One cannot recover the joint invariant by treating the two readings as independent.

## A dyadic singleton and its squared midpoint

For the two lifts at a dyadic depth 2a, use P′=x²−1=t(t+2), C′=t² on each step-a orbit. Their ideal is (2t,t²). The clock contributes mt=0, so the common quotient is exactly Z⊕Z/gcd(m,2), again with an extra free rank m for the vertical simultaneous read. In particular the repeated midpoint can carry a large odd torsion factor by itself, but the paired read erases it entirely. This is the marked-operator analogue of keeping a shared coordinate in an erasure register, not an assertion about lane faults on the actual prime wall.

## Exact replay

Rather than constructing large circulants, check the small presentation over the integers by its minors. Each nonzero torsion factor is a determinantal divisor divided by the preceding one. Units below are shown as 1.

~~~js
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a;}
function smith2(rows){
 let g=0,d=0;
 for(let i=0;i<rows.length;i++){
   for(const x of rows[i])g=gcd(g,x);
   for(let j=0;j<i;j++)d=gcd(d,rows[i][0]*rows[j][1]-rows[i][1]*rows[j][0]);
 }
 return [g,d/g];
}
for(let m=1;m<=4096;m++){
 const a=smith2([[0,2],[m,m*(m-1)/2],[0,m]]);
 const z=m%2?[1,m]:m%4?[1,2*m]:[2,m];
 if(a.join()!==z.join())throw Error(m);
}
~~~

The [marked Chan–Pak transfer dictionary](https://github.com/eliottcassidy2000/math/blob/5a6d98da8dbb4f78079d4af851171797c77ca585/research/ramanujan_chan_pak_rule90_integer_lift_signed_clock_rank.md) supplies the respective individual polynomial banks. The joint quotient adds an exact invariant for simultaneous access to those normalized banks, without supplying either an unweighted selector or a global geometric Frobenius descent.
