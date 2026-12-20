# The fourth terminal read is the first biased one on the opposite-endpoint symmetric Markov slice

Let a symmetric binary Markov chain have transition correlation λ with 0<|λ|<1. Fix both endpoint signs of an n-edge row, with n a power of two. In the terminal parity bank from the n adjacent products, the apex is fixed by the endpoints. By [Cauchy's Markov bridge law](https://github.com/eliottcassidy2000/math/blob/a67bce08e8241744c5b35d166566a29aa961723a/research/cauchy-gilbreath-markov-bridge-terminal-exact-law.md), a character whose edge mask has weight w has mean
```
(λ^w+E λ^(n−w))/(1+E λ^n),  E = endpoint product.
```
This follows also directly by expressing the symmetric chain through iid adjacent products and conditioning their total product. Complementary masks differ by the fixed apex character, so choose one representative for each complementary pair.

## First nonuniform read and its exact distance

When E=−1 the first two and the first three terminal reads, considered jointly with the fixed apex, are **exactly uniform on the endpoint slice**. The fourth read is the first for which this fails. The terminal masks are the first k monomials in complemented Boolean digits (indexed by n−1 minus the Pascal depth). For k≤3 they are contained in the span of a constant and two distinct coordinate functions, so every nonconstant mask is balanced. The conditional moment is then exactly zero. At k≥4 the bank includes the product of the two low-bit coordinate functions. That mask has weight n/4 and nonzero conditional moment.

At k=4, put β=λ^(n/4). The bank is invertibly equivalent to four iid signs of mean β conditioned on odd parity, by pooling edge products in the four residue classes. Counts of negative signs 1 and 3 each contribute four equiprobable configurations; their probabilities differ in odds by ((1+β)/(1−β))². Therefore the TV from uniform on the fixed-apex slice is exactly
```
|β|/(1+β²).
```

## Sharp exponential scale for every fixed k≥4

Set d=floor(log₂ k). All k monomials have degree at most d, because the smallest binary index with d+1 occupied bits is 2^(d+1)−1; the product of the first d coordinate functions is in the bank. Every nonzero Boolean function of degree at most d on m bits has support at least 2^(m−d). An induction proves this: slice on a bit appearing in a highest-degree monomial. If the two slices differ, their sum has degree at most d−1, and its support lower bounds the total support of the slices; if the function is independent of that bit, the support doubles. The constant case starts the induction. Applying the bound also to the complement shows that the smallest weight of a nonconstant character, allowing either representative, is n/2^d. The displayed product attains it.

Consequently, for fixed k≥4 and either endpoint product, the TV on the fixed-apex slice is Θ_k(|λ|^(n/2^d)) as n tends through powers of two at fixed λ. The lower bound is half the magnitude of the minimal-weight character, whose complement has strictly larger weight; the upper bound is half the sum of the magnitudes over the finitely many nonconstant characters. For agreeing endpoints, k=2,3 also have this scale with exponent n/2. The opposite-endpoint cancellation at k=2,3 is exact, not an error term.

This complements [the all-zero audit recursion](https://github.com/eliottcassidy2000/math/blob/a33efa61776dec488300c10781ed17419e4cc72f/research/shannon-gilbreath-endpoint-marked-exact-audit.md), which describes a different model with independent residue signs. Here the *increments* of the symmetric chain are independent before conditioning. Neither probabilistic model is asserted for actual primes.
