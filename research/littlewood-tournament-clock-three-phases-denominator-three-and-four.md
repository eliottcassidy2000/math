# All three phases: exact mass profiles at oscillation denominators 3, 4 and 5

Use positive period-three masses and x_0=0,x_1=1 under the path recurrence. At a given positive spectral parameter λ write the three coefficients as a,b,c, with a=2−λm_1, and similarly for b,c. Suppose the real monodromy is elliptic of exact projective order q (the first positive q for which its q-th power is scalar). Ask when all three spatial phases contain a zero. This continues the [denominator-two exclusion](https://github.com/eliottcassidy2000/abstract-structures/blob/22a45652e2df51f45fb0eab2d7c4e41b067d5508/abstract-concepts/periodic-dark-poles-mixed-phase-gcd-compression.md).

There is exactly one zero per occupied phase on the 3q-cycle. Two zeros in the same phase at separation 3h with 0<h<q would make a non-scalar elliptic power preserve a real line, impossible. Every gap between successive zeros is at least two and is not divisible by three when all three phases occur.

| q | Cyclic zero-gap lengths, up to reflection | Coefficients, up to the choice of phase origin |
| --- | --- | --- |
| 3 | 2,2,5 | (0,0,±1) |
| 4 | 2,2,8 | (0,0,±√2) |
| 4 | 2,5,5 | (0,s,s), s=±1/√2 |
| 4 | 4,4,4 | (s,s,s), s=±√2 |

The phase origin can be chosen at a zero in the displayed gap pattern, so translating a pattern means translating its zero bank and its coefficient word together. All displayed coefficients are below 2, hence give positive masses. In the q=3 nonconstant examples, normalizing the two equal masses to 1 makes the third either 1/2 **or 3/2**; both work.

**Proof.** The gap lists are forced by sums 9 and 12 with the restrictions above. The period trace is abc−a−b−c, hence ±1 at q=3 and ±√2 at q=4. A length-two gap makes the interior coefficient zero. With two such gaps the zeros have distinct intermediate phases, so the trace fixes the third coefficient as in row one or two. Conversely those two gaps occur when the starting zero is chosen just before the two correctly phased length-two blocks, and the scalar period closes the remaining gap.

For (2,5,5), place zeros at 0,2,7 mod 12. The first gap makes a=0, and the two length-five blocks have interior words (c,0,b,c) and (b,c,0,b). Their continuants are 1−bc−c² and 1−bc−b². Both vanish exactly when b=c and 2b²=1, giving trace −2b as required. Conversely these blocks all vanish and have the stated trace, so these zero marks repeat.

For (4,4,4), the three interior words are cyclic permutations of (a,b,c). Their length-three continuants are abc minus the sum of the two outer coefficients. Equal vanishing forces all three coefficients equal. Their common value is 0 or ±√2; value 0 has the wrong projective order. The others give a zero every fourth position. This proves necessity and sufficiency, and does not identify a spectral majorant outside these two orders.

## Denominator five: the first genuinely three-distinct masses

Write T for the trace and let φ=(1+√5)/2. At q=5, T∈{±φ,±φ⁻¹}. The gap restrictions now leave (2,2,11), (2,5,8), (4,4,7), and (5,5,5). With phase chosen at the start of the first listed interval, the coefficient words are respectively:

| Zero gaps | Coefficients (a,b,c) |
| --- | --- |
| 2,2,11 | (0,−T,0) |
| 2,5,8 | (0,−T+1/T,−1/T) |
| 4,4,7 | (−T/(T²−1),−T,−T) |
| 5,5,5 | (−1/T,−1/T,−1/T) |

For (2,2,11), the two zeros in the coefficient word give the result as above. For (2,5,8), the length-five block again gives 1−bc−c²=0 with a=0, so c(b+c)=1, and b+c=−T. For (4,4,7), the two length-four continuants are abc−a−c and abc−a−b, implying b=c=s and a(s²−1)=s. The trace is then −s. For (5,5,5), the three length-five continuants cycle among aT+1, bT+1, cT+1 (expand the four interior coefficients a,b,c,a and its rotations), forcing all equal. These coefficients do have the stated traces, since T^4−3T²+1=0 at q=5. All entries displayed are below 2. In each case the first two gaps and the scalar fifteen-step transfer force the third. This verifies sufficiency without presuming an extra repeated mark.

The (2,5,8) row has three distinct masses at every displayed trace. For example, at λ=2 and T=φ, the coefficients are (0,−1,−φ⁻¹), yielding masses (1,3/2,1+1/(2φ)), and zeros at 0,2,7 modulo 15. By the q≤4 classification no smaller oscillation denominator permits three distinct positive masses with all three phases marked. The irrational masses here agree with the separate [rational-coefficient obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/bc906529e1b8df55f115909688844cf2c04f5334/concepts/rooted-cycle-observations/rational-dark-poles-period-three-all-phases.md).
