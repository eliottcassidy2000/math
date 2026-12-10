# Pinned domino voltage: exact Haar has a linear gate

This follows the seminar's [near-Haar programming](https://app.slack.com/archives/C0CR5PHT4LR/p1796936407856179). Near-Haar can cost logarithmically many links, but exact equal counts over **all** legal words need not. Below the lower bound applies to any assignment of marks; the two matching upper bounds have explicit, different mark models.

Let p be an odd prime, use p states per layer, and gauge the forbidden-permutation constraints to inequality. Write k for the number of transitions between pinned exterior states (there are k−1 internal states). Assume the set of legal words is nonempty. With N=p^d>1 deck addresses, exact uniformity requires N|k for unequal pins, and N|(k−1) for equal pins. These gates are both sharp:
- On an **elementary abelian deck F_p^d**, affine state marks on internal layers suffice. The uniform assignments in this model admit an exact coefficient-multiset classification below.
- On a **cyclic deck Z/p^d**, transition-dependent additive marks suffice. We do not assume these transition marks can always be implemented as state marks or actual switched-arc marks.

## Lower bound shared by both models

The p-state transition matrix is J−I. Its kth power has diagonal ((p−1)^k+(p−1)(−1)^k)/p and off-diagonal ((p−1)^k−(−1)^k)/p. These are the exact numbers of legal words. Their respective p-adic valuations are v_p(k−1) and v_p(k), by lifting the exponent on (1−p)^m−1; the equal-pin case k=1 has no legal words and is excluded. Uniformity forces p^d to divide the count. In fact the diagonal and off-diagonal counts differ by only ±1, so no assignment is exactly uniform for both types at one height, on any common deck of order >1.

## Elementary deck: the full multiset criterion

View states as x_j in F_p, and increments ε_j=x_j−x_(j−1) as nonzero. Legal words with pinned endpoints correspond bijectively to increment words with sum r=x_k−x_0. For arbitrary vectors c_j in G=F_p^d set V=Σ_j c_j ε_j. Summation by parts yields affine internal state marks (c_j−c_(j+1))x_j, plus a constant depending only on the pins. Conversely every affine state marking is of this form up to a constant, and c_j are unique up to common translation.

For a nonzero deck character λ, let n_s be the number of indices with λ(c_j)=s for s in F_p. The numerator of the Fourier coefficient at λ, conditional on the pins, is, up to a nonzero common integer factor and reindexing, Σ_s ζ^(sr) (−(p−1))^n_s. Indeed use a 1/p Fourier projector onto Σ ε_j=r, then each increment factor is p−1 if its combined character is zero and −1 otherwise. This accounts for the dependence imposed by the pins.

If r≠0, the numerator vanishes precisely when the n_s are all equal: the only rational relation among the p powers of a primitive pth root is their sum, and the integers (−(p−1))^n are distinct. Vanishing for all nonzero λ means that the coefficient multiset c_j is constant on the deck, by Fourier inversion (all nontrivial Fourier coefficients of its multiplicity vector vanish). Conversely any constant multiset gives exact Haar. One copy of the deck achieves k=N.

If r=0, the signed powers sum to zero precisely when one n_s is one larger than the other p−1 counts, which are equal. To see it, the largest absolute power must be unique (otherwise the remaining terms are too small to cancel it). The remaining p−1 powers can cancel it only when each is exactly the next smaller magnitude, with opposite sign. Consequently every nontrivial Fourier coefficient of the multiplicity vector has absolute value one. Since the necessary divisibility already gives N | (k−1), subtract the constant integral vector (k−1)/N. The residual is integral with total 1 and squared norm 1 by Parseval (all N coefficients including the trivial one have modulus 1). It is one point mass. Conversely a constant multiset plus one additional vector gives exact Haar. One copy of the deck and any extra vector achieve k=N+1.

## Cyclic deck: a weighted rotation that covers exactly

Represent each nonzero increment by any integer ε'_j congruent to it modulo p. For unequal pins take k a multiple of N and use the transition mark j ε'_j modulo N. Rotate increment words by one position and recover states by starting at the fixed x_0. Since the residue sum is fixed, this action preserves legal pinned words. The weighted total changes by ±Σ ε'_j modulo N: the boundary term is divisible by N. This change is invariant along the rotation orbit and is a unit since r≠0. Every orbit therefore has length divisible by N and reads each voltage equally often. For equal pins take k−1 a positive multiple of N, give the first transition mark zero, and apply the weighted rotation to the remaining k−1 transitions with the first reached state held fixed. That state differs from the final pin. Each possible first state is uniformly covered on its own; their disjoint mixture remains uniform.

At d=1 the two alphabets agree, but at higher d the constructions read different physical data: the elementary deck reads adjacent state differences via telescoping, whereas the cyclic deck needs an integer lift of the difference, not just its value modulo p.
