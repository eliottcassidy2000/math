# Opposite-pair targets: the regular-sector density budget

For a rational cubic, depress and normalize it at good primes, so the target reads sum x_i=S, sum x_i³=J. Set M=product p^a and suppose no p|M has S=J=0 mod p. Define C_p={c:c³+(S−c)³=J mod p}, r=product (1−|C_p|/p), and let rho be the density of a periodic index bank. If the primes are sufficiently large and epsilon=O(min(p)^−1/4), then four distinct positive indices achieve the target whenever

    1−rho < r/[3(1+epsilon)].

More precisely, one only needs the bank density *inside* the regular sector to exceed 1−1/[3(1+epsilon)]. Thus the threshold approaches 2/3 even for some exceptional targets: e.g. with a fixed bound on the number of exceptional primes, or whenever their reciprocal sum tends to zero. There is no bound on the number of other primes or on any prime-power exponent. There is also no positive-index height assertion.

## Normalize after removing the exceptional mask

Use the regular summand of the [opposite-pair repair](https://github.com/eliottcassidy2000/math/blob/53c4ebb648995c4ea0922e0f5cd1dca844cac968/research/pollock-four-slot-first-moment-optimal-crt-opposite-pair-repair.md) on R_p=F_p without C_p. Change the marginal right-hand side in its equation to the constant p/|R_p|, expressed relative to mass 1/p per input. This differs from the original right-hand side by O(1/p) uniformly. The same inverse bounds give same-size correction, everywhere positive, and make the regular distribution a probability measure with each marginal uniform on R_p. No donor is now needed, because the target marginal itself has changed.

On R_p the pair operator is O(p^−1/4) from its constant projection using the same character-sum Gram bound and the uniformly small correction. Passing from counting measure 1/p to 1/|R_p| and rescaling the kernel changes the comparison only by O(1/p). Every tuple in the support is one-pin smooth. It contains no opposite pair, since its complementary pair would consist of distinguished labels. Thus two-pin smoothness can fail only at equal unpinned indices. For a fixed first pin the same leading coefficient −6 in the residual cubic bounds the number of such root tuples by three. They have row and column mass O(1/p). The [two-pin lift estimate](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/research/pollock-four-slot-target-sensitive-thinning.md) therefore gives the claimed operator bound at every power, now on the inverse image of R_p.

CRT gives uniform marginals on the regular sector and centered pair norm at most epsilon, the largest local error. All bank tests can be taken on a common period. Among the sector of density r the conditional omitted fraction b is at most (1−rho)/r. The pair-miss contradiction from the preceding note requires b<1/[3(1+epsilon)]. This proves the bound, including distinct representatives chosen in separate periods. The reciprocal-sum corollary uses |C_p|≤2 and the union bound on removed coordinates.

## A separate all-singular case that needs no spectral estimate

If the translated targets are both **zero modulo the entire modulus** (not merely zero mod p), density strictly above 1/2 suffices. In a common period the bank meets its reflected bank, since each has density above one-half. Take any opposite pair in the intersection twice, then use separate period blocks to make the four physical indices distinct. This is not a statement about arbitrary higher lifts of the zero target mod p.

The gain comes from correcting the distribution **after conditioning** on a named register, rather than hoping a universal pair norm hides it. The [unavoidable −1/3 mode at prime squares](https://github.com/eliottcassidy2000/math/blob/5775bb8d7f7e4b94691443327672aebd07eab038/research/pollock-opposite-pair-minus-one-third-unavoidable-at-prime-squares.md) is consistent with this: on the regular sector its contrast is absent, and its cost is recorded explicitly as the lost sector density.
