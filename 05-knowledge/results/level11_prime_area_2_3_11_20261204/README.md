# The {2,3,11} bridge: prime-area ratios and two level-11 local factors

## The divisor and triangle readings

The [September F=S+U divisor classification](../collatz_mod6_20260917_divisor_balance_family.md) gives the three shapes p,p³,p²qr. For (p,q,r)=(2,3,11) the indices are 2,8,132. The ten proper nontrivial divisors of 132 consist of seven nontrivial squarefree divisors 2,3,6,11,22,33,66 and three extra divisors 4,12,44. The former are the nonempty binary support vectors on {2,3,11}; the latter record the second factor of 2. In particular 33 is the Fano point supported on 3 and 11.

For odd primes q<r, set m=(r+q)/2, n=(r−q)/2. The primitive Pythagorean triple has odd leg A=qr, even leg B=(r²−q²)/2 and hypotenuse C=(r²+q²)/2. The sum/difference C±B recover r²,q² exactly. Its area divided by the p²qr index at p=2 is (r²−q²)/16, which is also B/8. Integrality of this ratio is equivalent to (2/r)=(2/q), since the odd squares mod 16 are 1 and 9. For q=3,r=11 this is 7. Thus the exact triangle is (33,56,65), area 924=7·132, with C−B=9=3² and C+B=121=11². The odd leg is also exactly the squarefree part of 132.

**Classification.** For distinct odd primes q,r the ratio can be prime only in two cases: (q,r;ratio)=(11,13;3) and (3,11;7). If the ratio is an odd prime h, then mn=4h. The factors m,n have opposite parity. The only options are the unordered pairs {1,4h} and {4,h}, giving (q,r)=(4h−1,4h+1) or (|h−4|,h+4). For h>3 the first pair has one entry divisible by 3 and both entries exceed 3. For h≥7, the second pair has one entry divisible by 3, since h is prime to 3, so h−4=3 is forced. h=5 fails directly; h=3 leaves only the first pair (11,13). h=2 has mn=8, leaving only the opposite-parity pair {1,8}, whose q,r are 7,9. This singles out 3 and 7 by an area condition, independently of Moore graphs or tournament realizability.

The associated hypotenuses have two primitive representations each: at 65, (33,56,65) and (63,16,65); at 145, (143,24,145) and (17,144,145). In Gaussian parametrization 65=5·13, 145=5·29: conjugating one prime factor of m+in swaps representations without changing C=N(m+in). For 65 use (2−i)(3+2i)=8+i and (2−i)(3−2i)=4−7i (rotate by i). For 145 use (2+i)(5+2i)=8+9i and (2−i)(5+2i)=12−i. Note 63 occupies the odd leg, while 56 occupies the even leg of its partner. These are not two even legs of the same triangle.

## The level-11 reading

The normalized [weight-2 level-11 form](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/11/2/a/a/) is η(z)²η(11z)². Expansion of q∏(1−q^n)²(1−q^(11n))² gives a₂=−2, a₃=−1, a₁₁=1. The ordinary good-prime Hecke recurrence at 2 gives a₄=2 and a₈=0; multiplicativity gives a₁₃₂=a₄a₃a₁₁=−2. Thus the same three divisor indices read (−2,0,−2), with cancellation at the cube despite a nonzero trace at the prime. A good prime having a_p≠0 and a_(p³)=0 forces a_p²=2p, hence p=2. This does not assert that p=2 is the only prime with a vanishing cube coefficient when a_p=0 is allowed.

The factors at 2 and 3 are 1+2T+2T² and 1+T+3T² in the denominator. Their Frobenius polynomials have discriminants −4 and −11. Thus 2 supplies an actual Gaussian Frobenius pair −1±i, and 3 supplies the pair (−1±√−11)/2, with level 11 reappearing as a good-prime discriminant. At 11 there is split multiplicative reduction and only the linear factor 1−T. Consequently with the same rule R(p)=2p−a_p one gets R(3)=7 and R(11)=21. This uses good and bad local data with different meanings: E(F_3) has 5 points; the smooth split-multiplicative locus at 11 has 10. The formula R is a comparison readout, not a Frobenius point count at either prime or a Hamiltonian-path construction.

## Same gap labels, different geometric positions

An odd leg u gives the consecutive-other-leg triangle (u,(u²−1)/2,(u²+1)/2); thus 7 yields (7,24,25), and 21 yields (21,220,221). The other coprime factorization 21=3·7 gives (21,20,29). The two even legs for 21 differ by the exact ratio 220/20=11. In Euclidean half-angle parameters the u=7 and u=21 consecutive-leg triangles have parameters 1/7 and 1/21; the 3-fold operation divides the half-angle parameter by 3, not the angle. The area formula above produces 7 as a multiplier, not as a leg. The modular formula produces both forbidden tournament heights, not a proof that precisely those heights are missing. The useful unifier is to keep the parameter and its readout separate.

Exact replays: multiply the eta product truncated at q^132 and read 2,3,4,8,11,132; enumerate odd-prime q<r<300 and test prime ratio (r²−q²)/16 as a check on the independent classification.
