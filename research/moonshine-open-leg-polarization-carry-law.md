# Prime-sensitive thresholds for open legs of an integral symmetric tensor

This is an exact finite tensor transfer from the marked contraction and lifting strategy in [Dong–Jiang–Jing–Ren, Uniqueness of the Moonshine Vertex Operator Algebra](https://arxiv.org/html/2612.27814v1), Sections 7–8 and 13–14. It complements [Euler's marked-chain recovery](https://github.com/eliottcassidy2000/abstract-structures/blob/e63c979e545e5c0f08e4edd08845b3f340a79851/research/euler-voa-open-leg-integral-cyclic-transfer.md). It does not compute the paper's contractions or transfer a VOA identification to finite graphs.

Fix an ordered integral basis e_i. For a symmetric d-linear tensor T, write T_alpha for its value on a basis multiset with multiplicities alpha_i, sum alpha_i=d. A read with at most r free legs partitions the argument slots into at most r blocks, then sets all arguments in each block equal to one formal basis-variable vector. Read all polynomial coefficients in those formal vectors, rather than just the function on a small field.

**The exact least number of free legs to recover T_alpha modulo p without dividing by p is**
```
r_p(alpha) = max_(k>=1) ceil( sum_i(alpha_i mod p^k) / (p^k-1) ).
```
The maximum is finite to check: once p^k exceeds d, the numerator is d and the denominator grows. The basis is marked throughout.

## Proof

An allocation matrix m_ij of basis indices to blocks, with block lengths ell_j=sum_i m_ij and row totals alpha_i, gives the coefficient
```
T_alpha · product_j (ell_j! / product_i m_ij!).
```
Other alpha cannot contribute to this monomial. The multiplier is a p-unit iff each column sums with no p-adic carries in its ordinary base-p digit addition, by Legendre's digit-sum formula.

Interpret each alpha_i as labeled coins of denominations p^j. A coin can be split into p smaller coins of the same label. A carry-free allocation gives at most p-1 coins per denomination in each column, so its total capacity per denomination is H=r(p-1). Necessarily the value of coins below p^k belonging to label i is at least alpha_i mod p^k, since it is nonnegative and congruent. The overall capacity below that denomination is r(p^k-1). This proves all necessary inequalities.

For sufficiency sweep from the highest denomination down. At level j, keep up to H coins and split the surplus down one level. If a_j is the total stock of original base-p digits, the excess satisfies E_j=max(0,a_j+p E_(j+1)-H). Unrolling at j=0 gives E_0=max(0,max_k sum_(j<k) p^j(a_j-H)). The assumed inequalities make this zero. Distribute the coins in each denomination arbitrarily into r bins of capacity p-1. The labels retain their correct values and no column carries; hence the chosen coefficient has a p-unit multiplier. Empty bins can be discarded. Conversely if all multipliers are divisible by p, a tensor supported on that single symmetric coordinate is invisible modulo p.

For extra integral precision, the least valuation of the displayed multinomial product over all allocations is the exact digit surcharge for that entry: one read realizes it and every read vanishes below its valuation. This concerns named symmetric coefficients, not arbitrary sewing maps.

## Four named tournament vertices

In characteristic two for degree four, multiplicity profiles (4), (3,1), (2,2), (2,1,1), and (1,1,1,1) require respectively 1,2,2,2,4 free legs. Thus two and three formal free legs leave exactly the same kernel: one fully distinct coefficient per set of four named vertices. For four vertices there is one missing tetrahedral slot. With three legs its best multiplier has valuation one (partition 2+1+1); the fourth removes that forced factor. The six tournament orientation bits index comparisons on this frame, but do not determine an arbitrary tensor entry. The actual conclusion is that lower-arity inputs cannot certify this slot by polarizing the same marked tensor.

Formal readout is essential: a polynomial can vanish on every input of a small field despite nonzero formal coefficients, as X²Y+XY² does over F2. Polynomial variables, or sufficiently many scalars in an extension for interpolation, are part of the test.

Archive parallels: [joint Newton–Smith precision](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) retains exact divisibility in one named basis; [the mixed-face obstruction](https://github.com/eliottcassidy2000/math/commit/2e3ed12) distinguishes proper-face agreement from full recovery; [the Y555 return](https://github.com/eliottcassidy2000/math/blob/d285dfc6bc38a40a03701e1caf0a87dbaacc7306/research/y555-ramified-return-full-six-slot-smith-law.md) gives a separate instance where a coarse return misses later valuation slots.
