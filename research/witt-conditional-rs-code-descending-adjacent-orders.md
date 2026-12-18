# Conditional Reed–Solomon codes for descending adjacent Hasse orders

Combine the [joint first-lift image](https://github.com/eliottcassidy2000/math/blob/a29df8056af4c13bd47016416b6a6bd434e097df/research/witt-joint-frobenius-rs-derivative-register.md) with the [all-digit linearization](https://github.com/eliottcassidy2000/math/blob/9826e0289ac277089c2b7c9ba74b952a48c7c809/research/witt-unramified-higher-lift-digits-same-frobenius-code.md). Fix the center polynomial modulo p^j, j≥1, in a full unramified q=p^f packet (p odd). At the next precision layer, suppose the complete named inverse-coefficient registers at orders p^(s+1), …, p^(s+r) are fixed to attainable values. Assume 1≤s<s+r≤f−1. The possible remaining vector at order p^s forms, up to one Frobenius permutation, a coset of an **ordinary Reed–Solomon code** of dimension K=(p−1)q/p^(r+1), length q and distance q−K+1.

Consequently K arbitrary distinct named reads recover the *whole* next register, and fewer cannot determine it in general. One can recover it even with up to e arbitrary errors and d erasures whenever 2e+d≤q−K. These are statements about the coefficient at a fixed precision layer, not its status as the worst Smith loss.

## Proof

Change the next center-polynomial digit by B, deg B<q. The all-digit formula says the change in the order-p^t register is the evaluation of B^[p^t]. Since evaluation at all q labels is injective in degree <q, keeping the higher-order vectors fixed forces every source monomial X^k with nonzero coefficient in B to have digits k_(s+1),...,k_(s+r) all zero. Conversely these zero-digit constraints are sufficient. Hasse differentiation at p^s keeps exactly k_s≠0, then sends k to d=k−p^s with no borrow. Its coefficient multiplier k_s is nonzero. The attainable output monomials therefore have zeros in the same r positions and digit d_s at most p−2, with all other digits unrestricted.

Rotate exponents modulo q−1 by multiplying by p^(f−1−s−r). This puts the r zero digits on top and the digit ≤p−2 immediately below them, so the allowed degrees are precisely 0,…,K−1. The constants and evaluation at zero are unchanged; q−1 is never an allowed exponent. This rotation is evaluation under a permutation of the field labels. Polynomial interpolation gives the read threshold; a product with K−1 distinct roots attains the distance, and the standard distance argument proves the error-erasure bound.

## Exact descending read budget

Starting at any highest t≤f−1 and reading consecutive orders downward, the successive new interpolation budgets are (p−1)q/p, (p−1)q/p², … . Their sum for L orders is q−q/p^L, the joint rank, so no coefficient information is paid for twice. Any K named sites can be picked at each stage. For example over F_81, reading orders 27,9,3 takes 54,18,6 readings, respectively. The final conditional code has distance 76 rather than 28 for the standalone view. In contrast, a general nonadjacent selection still has the joint dimension formula but does not by this argument have an MDS conditional read set.

The lower center-polynomial digits are fixed throughout. Conditioning only on the previously emitted register digits while allowing hidden lower polynomial digits to vary is a different problem.
