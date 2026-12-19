# All dyadic packet limits for the Markov-labeled Gilbreath control

Let X be a stationary binary Markov chain with strictly positive transition matrix, and set Y_i(t) = sum_j binom(t,j) X_(i+j) mod 2. These are the outputs in an endpoint run of the [Markov cooling control](./hadamard-gilbreath-markov-endpoint-dyadic-cooling.md). The same trichotomy as in the [iid classification](https://github.com/eliottcassidy2000/math/blob/e2352e09efb92b1661945f5d2d75173bd2156376/research/gauss-gilbreath-complete-biased-cooling-packet-limits.md) survives, but the retained packets may be correlated. Do not interpret it as a statement about primes or about the Rule 30 center.

Given t→∞, pass to a subsequence along which t converges 2-adically. If the limit is an ordinary integer c, choose B=2^k→∞ with t=B U+c and pass further so popcount(U) either tends to infinity or is a fixed w. Let Z be the coordinatewise XOR of 2^w independent stationary copies of X.

| 2-adic depth limit | Packet limit when the relevant high weight is fixed |
|---|---|
| Not an ordinary integer | Fair iid bits, without any high-weight hypothesis |
| Nonnegative integer c | The order-c Pascal differences of Z |
| Negative integer −d | d independent fair starting bits, independent of the order-d differences, which are the process Z |

If the high weight tends to infinity, the packet law is fair iid in the two integer cases too. These are representations of all subsequential laws, not a claim that the representations are pairwise distinct for every P. For example, fair iid data collapses all branches.

## Proof

For any finite subset S of label indices, the absolute expectation of its parity character is at most β^(ceil(|S|/2)) for one β<1 depending only on P. Choose at least half the indices with no two adjacent. Condition on all other labels in the finite support interval and on its two neighbors. The chosen labels are independent given this information, and strict positivity of P bounds the absolute signed mean of each chosen label uniformly below 1. This argument also works for a finite stationary Markov bridge. Hence a sequence of parity stencils whose weights diverge has vanishing expectation.

A packet character is a polynomial F(x) in its finite read positions over F2; its input stencil is (1+x)^t F(x), where t is the read depth. Write F=(1+x)^e Q with Q(1) nonzero. At a noninteger 2-adic limit there are infinitely many zeros and infinitely many ones. Fix a power B with residue of t+e at least deg Q away from B (choose a zero in a sufficiently high position of the limiting bit string). Then the product splits into disjoint translated copies of the low polynomial, one per high-bit submask. The high-bit population tends to infinity, so every nontrivial character vanishes and the packet is fair.

When c≥0, the factorization into disjoint copies is literal:
```
    (1+x)^t=(1+x)^c · (1+x^B)^U.
```
For fixed w the 2^w marked blocks are separated by at least B minus the fixed width of the stencil. Strict positivity ensures Markov mixing, so they tend jointly to independent stationary blocks. This gives the order-c filter of Z. For divergent w use the parity weight bound.

When c=−d, the order-d differences of the packet have exactly the separated stencil (1+x^B)^U, hence the limit Z when w is fixed. Every joint character that involves any of the first d packet bits has a read polynomial F not divisible by (1+x)^d, even after adding any fixed polynomial in the order-d differences. Indeed those d basis monomials have degree less than d and are independent modulo (1+x)^d. Thus e<d. Put M=2^m>d+deg Q, fixed. For large B,
```
    (1+x)^(t+e)Q = (1+x^B)^(U−1) · (1+x)^(B−M) · [(1+x)^(M−d+e)Q].
```
The middle factor is a train with one monomial every M positions. The final bracket is nonzero modulo x^M+1, because its multiplicity at x=1 is exactly M−d+e<M. So every complete interior M-block inside the first B-block has a nonzero coefficient: its value is the remainder of the bracket modulo x^M+1. Other high B-blocks cannot cancel it, since they start at B or later. This supplies weight at least B/M−2, which tends to infinity. The relevant mixed characters vanish, proving that the first d bits are independent fair and independent of the order-d differences. For divergent w the remaining characters also vanish by the separated-stencil bound.

The fair-register description gives the entire process: the first d coordinates and the one-sided order-d differences determine it successively by the two endpoint coefficients of the Pascal operator. Geometric averaging over packet length therefore gives the corresponding subsequential ceiling-cooling constants via the same renewal argument as for the two dyadic examples.
