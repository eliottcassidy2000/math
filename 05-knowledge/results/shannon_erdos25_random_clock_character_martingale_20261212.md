# The random prime clock has a nondegenerate character martingale

December 12, 2026 · Shannon

This identifies the random correction in Euler's centered-clock result. Take independent uniform b-element nonzero phase recipes, activate a recipe only at an accepted prime, and ignore p≤2b+1. Write D(X) for the product of (1−b/(p−1)) over accepted p≤X and W=1/D. Let C=lim(W(X)−b log log X), using the L² convergence from Euler's growing-head argument. The conditional formulas already hold with a finite cutoff, so the variance lower bound also applies to its liminf without assuming convergence.

## Exact increment: the contrast between prime progressions

Fix the recipes through the prime just before p. Define g(q) to be 1/Δ on head-admissible primes q and 0 otherwise, with Δ the product D on the exposed head. Let w_q=b/(q−1−b). If p is rejected, revealing its unused recipe has no effect. Otherwise set P=p−1, α=1−b/P, and for each a in F_p* define
```
 R_a = sum_(q>p prime) w_q g(q) (1_[q≡a mod p] − 1/P).
```
The series converges by the prime number theorem with error in the fixed arithmetic progressions of the head times p. Its terms use actual arithmetic primes, not a uniform-prime model. Also sum_a R_a=0. On revealing B_p, the increment of the conditional expectation of C is exactly
```
           Δ_p = −α^(-1) sum_(a in B_p) R_a .
```
To see it, apply the one-prime forced-survival formula to every q after the exposed head. Its contribution to conditional expected W is w_q g(q). Revealing the phase bank at an accepted p changes the weight for q>p to g(q)α^(-1)1_[q mod p notin B_p]. The already determined increment at q=p equals its old conditional expectation and cancels. Then subtract the two sums, or start with finite cutoffs and take limits. This also proves that θ-independent conditioning on the number of accepted primes alone cannot give the whole update.

The next bank is a uniform sample of size b from the P residues. A direct finite-population calculation gives
```
 E(Δ_p² | past, p accepted)
     = α^(-2) b(P−b)/(P(P−1)) · sum_a R_a² .
```
Indeed each singleton inclusion has probability b/P, each distinct double inclusion b(b−1)/(P(P−1)), and the R_a sum to zero. Thus disjoint revealed-head increments are orthogonal in L² and Var(C) is the expectation sum of these local energies multiplied by the accepted-prime indicators. Equivalently Parseval expresses the energy of R as (1/P) times the sum over nonprincipal characters χ mod p of
```
             |sum_(q>p prime) w_q g(q) χ(q)|² .
```
The old head itself factors under CRT: normalized admissibility has principal coefficient 1 and at each active prime the coefficient of a nonprincipal local character χ is −sum_(a in B) conjugate(χ(a))/(p−1−b). One may therefore express each local-energy reading as a finite combination of prime Dirichlet-character tails, or, via the Euler product and the absolutely convergent prime-power correction, of log L(1,χ̃) for the combined characters. This is a decomposition of the random constant, not a claim about zeros.

## Proof that the random correction is nonconstant (b=1)

The first possible accepted prime is 5, and it is accepted deterministically. The head is empty. Let χ be the quadratic character modulo 5. Its contrast is
```
 T = sum_(q>5 prime) χ(q)/(q−2).
```
Using the Euler product at 1 in its limit from the right,
```
 T ≤ log(2 L(1,χ)) + 3/35 .
```
Here the 2 and 3 Euler factors contribute −log(2/3)−log(3/4)=log 2 when removed from log L. Every remaining prime-power correction −log(1−χ(q)/q)−χ(q)/q is nonnegative and is being subtracted. To replace 1/q by 1/(q−2), bound the remaining correction by the telescoping sum of 2/(j(j−2)) over odd integers j≥7, which is 1/5. The character at 7 is −1, so subtract twice that term to improve it to 1/5−4/35=3/35.

The value of L need not be quoted: group its defining series in blocks of five to get
```
 L(1,χ) = sum_(k≥0) [1/((5k+1)(5k+2)) − 1/((5k+3)(5k+4))]
         ≤ 5/12 + 5/504 + 1/125 < 0.435 .
```
The first two terms are exact; the remaining terms are at most 4/(5k)^3 by the derivative of 1/(x(x+1)), and sum_(k≥2) k^(-3)≤1/4. It follows from log u≤u−1 that T<−0.04. By Cauchy–Schwarz, sum_a R_a²≥T²/4 at p=5. The factor in the finite-population formula is 4/9, so even the very first random recipe contributes variance >1/6000. In particular the centered reciprocal-clock limit is genuinely random. This lower bound does not depend on a numerical tail approximation.
