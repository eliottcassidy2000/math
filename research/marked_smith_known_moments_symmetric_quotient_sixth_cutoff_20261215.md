# The sixth rational-probe rank is sharp for a symmetric quotient

The [rational probe with known moments](https://github.com/eliottcassidy2000/math/blob/e4e767a75d9b201edd42c4eee2410cb07b49ef9b/research/marked-smith-rational-probe-with-known-moments-sharp-rank.md) gives an unrestricted lower bound hA+B, sharp through h=5. There is a stronger exact h=6 result for the subclass where the **quotient** by Bx−A is symmetric about an integer. This is a restriction on the signed difference after division, not on either original Smith spectrum alone. Keeping the quotient rather than only its output is the same distinction made by the archive's [marked-lattice register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md).

**Claim.** Let A>B>0 be relatively prime, h≥2 even, and let P=(Bx−A)Q be a nonzero integer Laurent polynomial with (x−1)^h dividing Q. Suppose that a common integer translation makes Q reciprocal. Then the positive coefficient mass of P is at least
```
hA+B+min(B,2(A−B)).
```
In particular, when 2A≥3B and h=6 the bound 6A+2B is sharp. For probe 2 this gives rank 14 in the reciprocal-quotient subclass, versus the unrestricted lower bound 13. No claim about ruling out unrestricted rank 13 is made.

## The central run cannot pay only once

Translate Q to center zero. The positive coefficient mass of Q equals its negative mass; call it T. Newton identities give T≥h. Also q0=−2Σ_(i>0)q_i is even, so T is even. The previous sign-run identity bounds the unmatched rank by (A−B)T plus B times the sum of absolute coefficients terminating its contiguous nonzero sign runs. Descartes gives at least h+1 such runs. If T≥h+2 this already gives the extra 2(A−B).

It remains that T=h. If q0=0, the reflection pairs the runs, so the even number of runs is at least h+2 and buys the extra B. If q0≠0, negate Q if needed so q0 is positive. Suppose its central run extends past zero. Then the positive multiset contains the center and both ±1. Convert each of the two T=h signed symmetric multisets into h/2 nonnegative radii, with two centered zeros contributing one zero radius. Square the radii. Equal moments below h give equal power sums of these squared radii through h/2−1. The two monic root polynomials therefore differ only by a constant. The positive one has roots 0 and 1. The negative one has all roots at least 4 since ±1 and the center are absent there. Below all its roots it is strictly monotone (each term of its derivative has the same nonzero sign). But it would have to take the same value at 0 and 1. This contradiction makes the center a singleton run. Its even absolute coefficient is at least two, buying the extra B.

## Exact h=6 example

Take positive quotient exponents ±5, ±6, ±11, and negative quotient exponents ±1, ±9, ±10. The sides have equal moments through 5: odd ones vanish, and the second and fourth are respectively 364 and 33124. The sixth differs. There are eight contiguous unit-coefficient sign runs, so multiplying by Bx−A has positive mass exactly 6(A−B)+8B=6A+2B. Shift both resulting spectra if nonnegative exponents are required.

```js
const up=[-11,-6,-5,5,6,11], down=[-10,-9,-1,1,9,10];
const q=i=>Number(up.includes(i))-Number(down.includes(i));
const sum=(xs,k)=>xs.reduce((s,x)=>s+x**k,0);
for(let k=0;k<6;k++)if(sum(up,k)!==sum(down,k))throw Error("moment");
if(sum(up,6)===sum(down,6))throw Error("first difference");
for(let A=2;A<=40;A++)for(let B=1;B<A;B++){
 let mass=0;
 for(let i=-11;i<=12;i++)mass+=Math.max(0,B*q(i-1)-A*q(i));
 if(mass!==6*A+2*B)throw Error("rank");
}
```

This constrains a rational read on a restricted class of integer spectra; it neither recovers the marked order nor asserts that Project 11's quotient lies in the class.
