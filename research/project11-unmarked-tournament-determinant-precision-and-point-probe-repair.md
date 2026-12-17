# Unmarked cyclic-tournament determinants recover the fixed-product Witt toll

The [marked triangle encoding](https://github.com/eliottcassidy2000/absolute-shtuka/blob/fca24e21ec97bbb567728d454e9cee0685d1b96c/sources/project11-trace-ideal-marked-three-sheet-tournament.md) loses v_p(h) digits when traces are pooled over h shores. That loss belongs to the trace readout, not to the unmarked matrix. The formal determinant has an exact integral decoder; base-ring scalar determinant evaluations need not have one. This is a fixed-product overlap comparison, not the terminal Project 11 witness.

## Formal detector, even with rectangular transfers

Let T be a cyclic block matrix on h named shores with only consecutive-shore transfer blocks, including the last-to-first block. Sizes can vary, and the matrices need not be invertible. Mark, temporarily, any shore i and let C_i be the h-step return there. For a commutative ring R,
```
det(I−zT) = det(I−z^h C_i).
```
Indeed deleting shore i in I−zT leaves a block triangular matrix with unit diagonal; its inverse is a finite geometric sum along the remaining chain. Eliminating those shores gives Schur complement I−z^h C_i, since there is only one possible chain of blocks returning to i and its transfer is exactly the ordered product. This proof works in R[z], using no division by h, no invertibility of transfer blocks, and no extension at primes. It also shows that all shores give the same return determinant in the det(I−zC_i) convention, even at different sizes. For the degree mark one still needs the actual size of the intended return shore, or knowledge of the equal-size construction; det(I−zC_i) alone cannot see extra nilpotent dimensions.

When C is the companion of G(U,V)=Σ c_j U^(D−j)V^j, c_0=1, read coefficient z^(hj) of the pooled formal determinant to recover c_j at the **same** precision. This recovers the [fixed-product trace ideal](https://github.com/eliottcassidy2000/absolute-shtuka/blob/88d99e6ad949f528147d9f6f12bb1a14e2e62bba/sources/project11-colliding-product-trace-ideal-exact-shift-toll.md), and by direct differentiation also the two-leg coefficient matrix in the [directional Smith test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0d1b9c1e6c0ae4aa27f2b47a809fafc634a1314d/sources/project11-directional-shift-stabilizer-hankel-smith.md). In the prior mod-27 example the two full trace tapes agree but the determinant coefficient at z^6 is −9 in the split case and zero in the coincident case.

One must decimate before applying the cost formula. Differentiating the inflated homogeneous form G(U^h,V^h) directly gives derivative content exactly h times the original content: every derivative coefficient is multiplied by h, in separate exponent positions. For scalar toll modulo p^k set l=min(k−1,v_p(D)). Only coefficient slots with v_p(j)<l need be read, at precision p^(l−v_p(j)). For arbitrary monic integral G this coordinate bank is worst-case sharp: along the all-zero nonleading coefficients transcript, a missing slot, or one digit less than specified, permits a single perturbation in that slot which lowers the content. This is not a lower bound on probes of an already named product with further split-root restrictions.

## Base-ring point queries fail, even if every query is made

Take a prime p, v_p(h)=a≥1, and integer s≥1 coprime to p. At all ordinary integer x,
```
((x^h)^p−x^h)^s = 0 mod p^((a+1)s).
```
For p∤x use Euler's exponent for modulus p^(a+1), since h(p−1) is divisible by p^a(p−1). For p|x, the factor x^h already has valuation at least h≥a+1. Choose D≥ps divisible by p^((a+1)s). Take the two normalized companion determinant polynomials f_0(y)=1 and f_1(y)=1+(y^p−y)^s, homogenized to the same degree D. Their unmarked numerical determinants f_i(x^h) agree at **every** scalar x modulo p^((a+1)s), but the coefficient of y^s in the second is a unit. Therefore at shift modulus p^((a+1)s+1) the first toll is 1, and the second is p^((a+1)s). This example is in the arbitrary monic integral companion sector and does not assert these perturbations split into prescribed linear factors. For h=p=3 and s=1 one can take D=9: all mod-9 scalar determinants agree, whereas the shift tolls mod 27 are 1 and 9. The formal determinant distinguishes them already mod 3.

## Sharp coefficient recovery over an unramified evaluation ring

Suppose point values are supplied in an unramified residue ring modulo p^k with residue field F_q, q=p^f. A full degree-at-most-D normalized coefficient vector can be recovered uniformly, at that same precision, from scalar values of f(x^h) **iff**
```
1 + (q−1)/gcd(h,q−1) ≥ D+1.
```
The left side is the number M of distinct hth powers including zero in F_q. If sufficient, choose D+1 distinct such images, lift preimages, then apply Vandermonde interpolation at their powered lifts. The differences are units, so no p-adic digit is lost. If insufficient, choose lifts of all M images, including zero, and multiply the product of the M corresponding linear factors by p^(k−1). The resulting nonzero degree-M perturbation has constant zero and vanishes at every scalar hth power modulo p^k, by reduction. To show nonrecovery even for integer coefficients in situations where the displayed ring is an extension, use the lift of the residue polynomial y(y^((q−1)/gcd(h,q−1))−1), which has integer coefficients and exactly that residue root set. Thus arbitrary adaptive querying cannot improve the field-size threshold for recovering all coefficients. At the critical scalar precision the threshold is sharp **even for the toll**, except when the degree already makes the toll constant. Put l=min(k−1,v_p(D)). For l=0 the degree alone prices the shift. For l≥1 and M≤D, compare f₀=1 with f₁=1+p^(l−1)(y^M−y). Both have identical powered point values modulo p^l, while the coefficient of y is −p^(l−1), one digit below the degree-limited cap l. Their shift costs differ by a factor of p. If M≥D+1, reconstruct the coefficients modulo p^l as above, which is exactly the precision needed for the scalar toll. The necessity does not assert a matching threshold when supplying more than l evaluation digits.

Example: h=3,p=3,D=9. Over F₉ there are only 9 powered images, one short of the uniform coefficient threshold, whereas F₂₇ has 27, so precision-preserving reconstruction becomes possible at unramified degree three. An algebraic evaluation ring is extra measurement access, not a proof that the arithmetic local models glue in the Lean source.

This uses the archive's distinction between a [named matrix mark](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-binary-matrix-halves) and a [period/cokernel readout](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/period-vs-cokernel): here the matrix admits a coarser-looking invariant that retains the relevant data, while an apparently unlimited sequence of evaluations of it may not.
