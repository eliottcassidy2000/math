# Negative dyadic offsets: an exact geometric interpolation

In the [joint three-state Markov cooling model](./hadamard-gilbreath-joint-markov-cooling-order-reversal.md), put F=C/(2-rho). For every fixed d>=1, the scaled safe mass at depth t=2^k-d is exactly, in the rare-event limit,

    R_(-d) = F + (rho/2)^d (R_0 - F).

Thus all negative offsets are on the same side of the fair-packet benchmark as the dyadic rung, in a strict monotone order unless they all tie. The [positive offsets](./hadamard-gilbreath-joint-markov-positive-offsets.md) obey no such monotonicity. Both statements concern random tapes, not actual consecutive primes.

## Proof

Write B=2^k. A run of B-d+j endpoints yields j binary outputs y: an endpoint pair evolves by XOR, so y_i is the pairing of a translated (1+X)^(B-d) with the run. If j>d, applying the d-th XOR difference to y produces j-d comparisons between the first and last (j-d)-letter words: (1+X)^d(1+X)^(B-d)=1+X^B. The conditions for y=0 are precisely (1) these word pairs match and (2) the first d output bits are all zero. If j<=d only condition (2) is used with j bits.

For fixed j, given either both boundary words or no boundary words as appropriate, the first min(d,j) output bits tend to independent fair bits. Indeed any nonempty XOR of those bits is encoded by P(X)(1+X)^(B-d) for nonzero P of degree <d. If M is a power of two at least d and k is large, this polynomial is

    [ P(X)(1+X)^(M-d) ] (1 + X^M + ... + X^(B-M)).

The first bracket is nonzero of degree <M. Hence the XOR probes a nonempty pattern in every M-block. Discard the bounded end portions, select a growing number of nonadjacent probed sites and condition on the rest of the run. The selected sites become independent Markov bridges of length two. Their conditional biases are uniformly bounded away from 1 in absolute value by strict positivity of T; the product tends to zero. This works uniformly for every prescribed boundary word pair, and binary Fourier inversion gives the fair register.

For j<=d the scaled safe weight is therefore C rho^(j-1) 2^(-j). For j>d, take j'=j-d. The run now has exactly B+j' sites and the same two boundary words as the dyadic case with j' windows, but normalization is rho^(B-d) instead of rho^B. The scaled safe weight is (rho/2)^d times that dyadic term. Sum to get

    C/2 * (1-(rho/2)^d)/(1-rho/2) + (rho/2)^d R_0.

The geometric run tail justifies summation and the same excursion argument gives limiting no-ceiling probability exp(-pi_* s [C/(1-rho)-R_(-d)]). In particular the three-state reversal implies a reversal between the dyadic rung and **every** fixed negative offset, not merely -1.
