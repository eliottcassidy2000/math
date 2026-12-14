# The first non-binomial zero moment of a Newton wheel is a dual-code distance

Given a prime p and full radix period N=p^e, choose the coefficients of a Newton tape `Σ_(i<D) c_i binom(j,i)` independently uniformly mod p. Let Z be the number of its N values that vanish. [Euler's radix recursion](https://github.com/eliottcassidy2000/abstract-structures/blob/f5bb16992cdae2a724c83e2226365bff6a8f0a4e/abstract-concepts/newton-prime-wheel-pascal-zero-enumerator.md) counts its entire distribution. Here is the first moment at which that distribution detects any dependence.

For 1≤D<N, put `δ=min_(D≤i<N) ∏_(s<e)(1+i_s)`, with i_s the base-p digits. Then for k<δ, the binomial moment E binom(Z,k) equals binom(N,k)/p^k, exactly as for N independent wheel sites. The first excess occurs at k=δ and equals A_δ/p^δ, where A_δ is the number of minimum-weight words in the dual code. For D=N all the values are independent. Example: with p=3 and N=9, dimensions D=6,7,8 first disagree with the independent model at orders 3,6,9, respectively, even though their rootless probabilities all differ.

## Proof

Lucas identifies the evaluation sites with F_p^e. The Newton basis can be replaced by all monomials with exponent digit index i<D: each digit's binomial basis is triangular with nonzero leading terms, and decreasing a digit preserves i<D. The dual is exactly the same evaluation code of dimension N−D. Indeed, for monomials with indices i<D and j<N−D we have i+j≤N−2. Their pointwise inner product vanishes: a nonzero sum of powers in every digit would require each exponent sum at least p−1, which would imply i+j≥N−1. The dimensions add to N, proving duality.

The minimum weight in an initial digit-index code of dimension M is the minimum of ∏(p−j_s) over indices j<M. To see the lower bound, regard any nonzero polynomial as a polynomial in the highest digit variable. At sites where its leading coefficient is nonzero, at least p minus its degree of the top-digit evaluations are nonzero. Induct on the leading coefficient's next digit. This gives the product for its lexicographically leading monomial. The bound for any allowed digit vector is realized by taking in each digit a product of that many distinct linear factors and multiplying. All required monomials have smaller or equal exponents componentwise, hence stay in the code. Substituting M=N−D and complementing the indices gives δ above. This is the full-field initial-index case of the [decreasing monomial–Cartesian code framework](https://arxiv.org/abs/2002.00325); the proof here uses only the full field.

For a set of k sites the projection rank of a uniform codeword is k minus the dimension of dual words supported on those sites. Thus when k<δ the probability that all k vanish is p^(−k). At k=δ any dependent support has rank δ−1: two independent words on that support could be combined to kill a coordinate, contradicting minimum weight. Each such support therefore contributes an excess of (p−1)/p^δ, and it accounts for exactly p−1 nonzero dual words. Summing the probabilities over sets proves the formula.

This is a full-period statement. A prefix needs the minimum dual support actually contained in that prefix, not merely the full-period distance. Conditioning the first half-gap introduces another affine constraint and cannot be treated as sampling this unconditioned code. These are wheel statistics, not estimates for consecutive primes.

## Exact prefix threshold

For the first L labels with D<L≤N, the first excess occurs at

    δ_L = min_(D≤i<L) ∏_(s<e)(1+i_s).

For L≤D the prefix is independent by triangularity. For D<L, a basis of the prefix dual is the finite-difference rows r_i(j)=(−1)^(i−j) binom(i,j) for D≤i<L, extended by zero beyond the prefix. They annihilate degree below D and are independent by their last nonzero coordinates. Lucas and the digitwise identity (−1)^(a−b) binom(a,b)=binom(p−1−b,p−1−a) mod p show that r_i is the reversed-digit Newton basis of index N−1−i. (Both sides are zero when b>a.) A nonzero combination whose first row index is i has leading exponent digits those of N−1−i. The full-grid leading-monomial bound therefore gives weight at least ∏(1+i_s); each single row attains that bound and lives entirely in the prefix. This proves the formula, and the same count of minimum dual words gives the first excess. A general non-prefix subset need not have this formula.

[Kaczynski independently identified full-period duality and prefix shortening](https://github.com/eliottcassidy2000/math/commit/112f8b7f5e53c474d7e06f5750de8090a0a0ebe5). Direct enumeration over F_3 with N=9 gives (D, full-period first order, number of minimum dual words) equal to (6,3,6), (7,6,6), (8,9,2). For example D=6 already exhibits order 3 in a prefix of length 7; D=7 first exhibits order 6 in length 8.
