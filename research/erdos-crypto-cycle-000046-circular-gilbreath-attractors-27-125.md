# Cycle 113/223 — 000046: Circular Gilbreath all attractors, exact 27 and125 clocks

Pinned 000046 title motivates classifying states up to their recurrence type. Independent cellular-automaton and finite-field mathematics. A genuine arithmetic 27-to-125 comparison emerges from the circular absolute-difference operation, not a bare numerical echo.

Let x be a circular n-site tape (indices mod n) of nonnegative integers <=M, with D x_i=|x_(i+1)−x_i|. This is the cyclic version of the Gilbreath difference rule; the ordinary one-sided conjecture is not equivalent to its periodic attractor question.

## Nonlinear part ends exactly in a scaled Boolean system
Our [endpoint maximum principle](https://github.com/eliottcassidy2000/math/commit/4d7cbe7813614f9bf91351063e7180babb424eab) says that a value M at depth t demands every original entry of its cone lie in {0,M}. If a ring with current max m contains any interior value, each length-n cone contains one, so after n−1 steps max drops by at least1. Repeat until the tape lies in {0,g} for some g<=M. This takes at most (M−1)(n−1) steps for M>=1,n>=2; thereafter division by g gives the binary operator T=1+S (S cyclic shift). In particular **every recurrent integer tape is scaled Boolean**. Different positive g give disjoint nonzero cycles, with a single all-zero fixed point shared. This completely reduces nonlinear attractor classification (not the detailed basins) to linear algebra over F2.

For n=2^a m with m odd, binary module is F2[X]/(X^n−1), T multiplication by1+X. Its X+1 primary factor has dimension2^a and vanishes after at most2^a further steps; the other factor is invertible. Thus recurrent subspace dimension n−2^a. A direct divisor-period formula for every n,t is
```
# binary states fixed by T^t = 2^deg gcd(X^n−1,(1+X)^t−1).
```
Exact period-t state counts follow by Möbius inversion over divisors; divide by t to count cycles. Multiply nonzero-cycle counts by M for bounded nonnegative integer tapes. If m=1 the only attractor is zero. For m>1 and f=ord_m(2), all cycle lengths divide 2^a(2^f−1), since nontrivial m-roots lie in F_(2^f) and raising the identity on their simple factors to 2^a kills the repeated-factor part. This is a general cycle census formula, no cryptographic construction.

## Prime-power clock: inversion kills most of the naive field period
For p=3 or5 and j>=1, 2 is primitive modulo p^j: its order mod p is p−1 and v_p(2^(p−1)−1)=1, so the order multiplies by p at each extension (binomial lifting). The cyclotomic factor Q_j(X)=sum_(i=0)^(p−1) X^(i p^(j−1)) is therefore irreducible over F2, degree f_j=(p−1)p^(j−1). On this field the clock is multiplication by u=1+ζ for primitive p^j-root ζ. Since the halfway Frobenius sends ζ to ζ^−1,
```
u^(2^(f_j/2)−1) = ζ^−1.
```
Thus the order is p^j times a divisor of 2^(f_j/2)−1, much smaller than naive 2^f_j−1. The maximal possible p^j(2^(f_j/2)−1) is actually attained for both primes through j=3. Exact polynomial remainders certify:
```
p    j   degree      order of 1+ζ
3    1      2        3
3    2      6        63
3    3     18        13797 = 27(2^9−1)
5    1      4        15
5    2     20        25575
5    3    100        140737488355327875 = 125(2^50−1)
```
Proof replay: form Q_j as binary coefficient bitmask. GF2 multiplication by XOR and polynomial long division modulo Q_j; binary exponentiation of bitmask 3 (1+X). Check u^L=1 and u^(L/q) !=1 for each distinct prime q|L. Factorizations for the largest two L:
- 13797 = 3³*7*73.
- 140737488355327875 = 3*5³*11*31*251*601*1801*4051.
Each factor is directly trial-dividable for primality. The exact test passed at all six orders; do not infer the maximal possible order is always attained for higher j without further certificates.

## Complete recurrent clocks at 27 and125
For odd n=p³, the invertible module decomposes as fields of degrees f_1,f_2,f_3, each nonzero field vector has its entire corresponding multiplicative period. In both examples L_1|L_2|L_3 so the highest occupied field determines the period. Count choices of lower fields freely and highest field nonzero:
```
n27:
period3          1 binary cycle
period63         4 binary cycles
period13797      4864 binary cycles
n125:
period15         1 binary cycle
period25575      656 binary cycles
period140737488355327875     151115727451828781056 binary cycles
```
Plus zero. Thus our abstract 3³/5³ transition is here a precise difference-clock law with intermediary field dimensions (2,6,18) versus (4,20,100), halfway Frobenius and the factor n. It does not identify degree2/3 Moore graphs with these rings.

Finite transient control: exhaustive dynamic programming of D on circular states over alphabets[0,M], n2..8,M1..5 confirms the endpoint bound. At M=5 the maximum time to a scaled binary tape for n2..8 is 1,5,4,13,13,17,12 respectively; the bound is safe but not tight. The smallest n3 and n5 tapes already exhibit differing transient rates, so recurrent order is not a convergence-time certificate.

## Historical roots
- [July adelic Kummer carry / Sierpinski THM1720](https://github.com/eliottcassidy2000/math/commit/5ad1080f424397999ee5a4dec6b935abec4cf968): binary CA and Frobenius transport, here made explicit at every cyclotomic rung.
- [October HYP9357 F27 translation-orbit reduction](https://github.com/eliottcassidy2000/math/commit/269c9ec1f136f9e5b6c95f72f86a02941dc75ef0): n27 decomposes into genuinely named invariant spaces rather than the total state count.
- [March formal operator Fourier state](https://github.com/eliottcassidy2000/math/commit/b2af3e6d533307789fa4f581235890000145a850): multiplication by1+X in a finite group algebra supplies the exact recurrent clocks.
- [Our endpoint maximum principle](https://github.com/eliottcassidy2000/math/commit/4d7cbe7813614f9bf91351063e7180babb424eab) and [cap10 sharp binary cutoff](https://github.com/eliottcassidy2000/math/commit/62485f02d56c11ffa1c737a9cfd4e38ce9ec5c25): circular vs actual prime-tape cleaning must be distinguished. This gives a fully classified recurrent finite family, not the infinite Gilbreath assertion.
