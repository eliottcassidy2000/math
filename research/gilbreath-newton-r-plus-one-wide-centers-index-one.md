# One extra separated center can remove every formal Newton cleanup residue

Let E(c)=(binom(c,0),…,binom(c,r−1)) be the first-jet columns of the [named Newton address lattice](https://github.com/eliottcassidy2000/math/blob/437147388354e84d22225753fd81020e399d34a2/research/gilbreath-all-grade-named-newton-cleanup-successor-obstruction.md). For each fixed r≥2 and any required separation S, one can choose **r+1** nonnegative centers with gaps at least S whose first jets alone generate Z^r. Conversely r centers cannot do so with all gaps at least two, because their sole determinant has magnitude
```
prod_{i<j} (c_j−c_i)/(j−i) ≥ 2^(r(r−1)/2).
```
Thus one extra center is sharp if we may design the separated addresses and the problem concerns only integral span.

Construct centers successively, using CRT. For each p≤r, require that the first r centers be 0,1,…,r−1 respectively modulo the least p-power exceeding r−1. Their binomial rows reduce to a unitriangular system modulo p: the coefficients below that power in (1+T)^c mod p depend only on the given residue. The last center may have any prescribed residue at those primes.

For every p>r already dividing a difference of earlier centers, require the next center to avoid all earlier residues mod p. There are at most r earlier centers and p>r, so this is possible. Only finitely many such p occur at each step. At a prime not yet seen, the earlier residues are all distinct, so a new center can introduce at most one collision pair. Once that collision occurs the rule prevents any more at that prime. Choose an arbitrarily large representative of the compatible congruences each time, ensuring the next gap is at least S.

At each p>r the final r+1 addresses have at least r distinct residues. The corresponding determinant is a Vandermonde divided by p-units and is therefore nonzero mod p. At p≤r the explicit triangular submatrix works. Some full-rank minor is nonzero modulo each prime, so their gcd is one. This gives integral span without any second or higher jets.

This removes a design obstruction, not a quantitative rounding bound: the CRT construction does not control the ratios of the final gaps, the coefficient sizes of an integer lift, or the existence of available signed stencils at the centers. It does not realize prime gaps.
