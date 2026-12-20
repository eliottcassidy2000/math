# Exact terminal parity laws for two-state Markov bridges

[Hadamard's endpoint-conditioned Markov bound](https://github.com/eliottcassidy2000/math/blob/5c93e8387be7ec96d1acae2d65d6b9de2f3c8cfa/research/hadamard-gilbreath-dyadic-derivative-endpoint-mode.md) applies to any positive two-state chain of prime-residue proxy signs. Here the terminal character can instead be evaluated exactly by a two-state transfer matrix, and the symmetric model gives the entire endpoint-conditioned law. Neither result assumes a Markov law for actual primes.

## Any binary transition matrix

Order the state labels +,−, write P for the transition matrix and D=diag(1,−1). A character of the gap-parity bank selects a binary edge mask a. The edge gap sign is the product of the two adjacent site signs. Consequently, under fixed endpoint signs x,y the selected product has expectation

    ( ∏_(j=0)^(n−1) D^(a_j) P D^(a_j) )_(x,y) / (P^n)_(x,y).

For n dyadic and the last k fringe reads the mask repeats a block of length B, where B is k rounded up to a power of two. The numerator is a single two-by-two block matrix to the power n/B. This calculation handles every named Fourier character, not just individual reads.

For the last two reads, the non-apex character selects alternate edges. Up to a fixed endpoint sign depending on which alternating phase is used, its numerator is the corresponding entry of (DP)^n. Indeed alternating blocks have product DPD P=(DP)^2. Write u=P(+,-), v=P(-,+), λ=1−u−v, d=v−u. The matrix DP has trace d and determinant −λ, so its eigenvalues are the roots of

    z²−d z−λ=0.

For 0<λ<1 and d≠0 they have different magnitudes and the larger radius is (|d|+sqrt(d²+4λ))/2. Every entry of its leading spectral projector is nonzero, since the two off-diagonal entries of DP are nonzero and so neither left nor right eigenvector has a zero coordinate. Thus for each endpoint pair the two-read conditional TV from the fair apex slice has exactly this exponential rate in n (it is one half of the absolute non-apex bias). The divisor (P^n)_(x,y) tends to the strictly positive stationary probability of y. For d=0 and n even, (DP)^n=λ^(n/2) I, so the off-diagonal endpoint slices are exactly fair.

## Symmetric bridge, all read counts

If u=v, the adjacent sign products are iid with mean λ before conditioning. Given either starting sign, imposing the ending sign is just conditioning on their total product E=xy. Pool the products in the B disjoint low-address classes as in the dyadic Pascal decomposition: the pool signs are iid of mean β=λ^(n/B), and the endpoint bridge conditions just their total product to equal E. The observed fringe is the rank-k Pascal read of this conditioned product law.

In particular, for a named character consisting of w pools its conditional moment is

    (β^w + E β^(B−w)) / (1+E β^B).

This formula recovers exact cancellation for half-weight masks on the opposite-endpoint slice. For the full B-read bank the map is invertible, so TV from the uniform endpoint slice is exactly the TV between Bin(B,(1−β)/2) and Bin(B,1/2) **both conditioned on parity E**. The rank-k bank is a projection thereof, not a bank of conditionally independent biased observations. The formulas are finite and use only a product of 2-by-2 matrices or an explicit binomial law.

For example, P with u=1/10, v=3/10 has λ=3/5 and d=1/5: at two reads the exact slice rate is (1+sqrt(61))/10 per gap, whereas a one-site conditional bound need not give the sharp exponent. For the fair symmetric model λ=0, every nonconstant/non-apex character vanishes exactly.
