# No rational affine coupling synchronizes the sharp Pollock jumps indefinitely

The [common-jump census](https://github.com/eliottcassidy2000/abstract-structures/blob/f865890ff497ef8815398949078ef3e82ac064fa/concepts/pollock-local-vs-global/sharp-jump-common-split-prime-digits.md) forces the tetrahedral and octahedral sharp families to use the same jump d. This note allows a fixed rational affine calibration between the jumps. **No nonconstant rational affine calibration permits common divisibility at arbitrarily high powers of any one prime.** More strongly, for each calibration all possible common norm divisors are confined to the divisors of one fixed nonzero integer (up to the scaled norm denominators).

Write
```
A_c(d)=56d³+36d²+cd,
G_c(d)=28A_c(d)²−1296A_c(d)+139968.
```
These are the numerator polynomials for the old norms: the respective old norms are G_16(d)/54² and G_19(d)/54² for the tetrahedral and octahedral sharp families. We prove the purely algebraic statement even without the jump congruence and positivity restrictions of those families.

## The depressed cubic coefficient forbids every affine calibration

Work over K=Q(√−3). Each G_c factors, up to scalar, as (A_c−α)(A_c−conj α), where α=(162+270√−3)/7. At the prime over 13 determined by √−3≡6, α≡2. The reduced octahedral cubic A_19−α becomes
```
4d³+10d²+6d−2  mod 13.
```
It has no root, as the 13-value replay below checks. The leading coefficient is a unit at this prime, so a root in K would be integral there and reduce to a root. Thus A_19−α is irreducible over K; its conjugate is irreducible as well.

Suppose G_16(d) and G_19(ud+h), with u,h rational and u≠0, had a common complex root. One of the two irreducible octahedral cubic factors after substitution would divide one of the tetrahedral cubics over K. They have the same degree, so the two monic cubics must agree. Translation to the depressed coordinate removes the quadratic coefficient and leaves the linear coefficient
```
P_c = c/56 − 27/196.
P_16 = 29/196,        P_19 = 79/392.
```
A translation does not alter this coefficient; an input scale u changes it to P_19/u² after making the cubic monic and depressing it. Equality would therefore force u²=79/58. This is not the square of a rational number. This obstruction does not depend on which conjugate outer roots were chosen.

## Finite depth, and a lower bound on allowed skew

Write the calibration as d_o=(s d_t+l)/t for integers s,t≠0 and l. The two integer polynomials G_16(d) and t⁶G_19((sd+l)/t) have a nonzero resultant R. The integral Sylvester identity expresses R as an integer-polynomial combination of them. Hence any M dividing both old norms for a pair of integer jumps satisfying the proposed relation divides R. In particular no prime supports synchronization to unbounded depth under that fixed relation. This is stronger than requiring the *same* second digit; it rules out any fixed rational linear scale and offset, even chosen to match several local digits.

For a varying **integer shift** h=d_o−d_t, the resultant R(h)=Res_d(G_16(d),G_19(d+h)) is a polynomial in h of degree 36 with nonzero leading coefficient (take the product of the second polynomial over the six roots of the first, with multiplicities). Thus a common modulus M implies
```
M ≤ |R(h)| ≤ C(1+|h|)^36
```
for an absolute constant C. In particular any sequence of common modulus depths tending to infinity must have unbounded shift, at least order M^(1/36) by this elementary bound. This exponent is a resultant bound, not claimed to be sharp. Different jumps chosen separately can still lift, as in the prior split-depth results.

```js
const residues=Array.from({length:13},(_,d)=>((4*d**3+10*d*d+6*d-2)%13+13)%13);
if(residues.includes(0)||(6*6+3)%13||(7*2-162-270*6)%13)throw Error("irreducibility reduction");
if(29*2!==58||79%2!==1||79%29===0)throw Error("slope ratio");
```

The marked overlap is the **registered jump relation**, not the two independent local solvability statements. The invariant that defeats all rational affine calibrations is the depressed cubic's linear coefficient, before any modular lift is attempted.
