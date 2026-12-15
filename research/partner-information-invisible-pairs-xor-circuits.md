# Pair-blind read banks can detect a common partner at any prescribed order

The [fourth-power pair law](https://github.com/eliottcassidy2000/abstract-structures/blob/257b6c2e3964a7b6315d0d8a13341dcb82be99a5/marked-matching-walk/noisy-port-fourth-power-information.md) and [rotating-bank overlap](reconnection-rotating-pools-projector-overlap.md) price the pair score. There is an exact higher-order obstruction to using either as a universal detection bound: all pairs can be information-free and the full packet can have positive total variation.

## 1. A literal XOR circuit

Let r≥3, X a uniform (r−1)-bit label, and define r binary reads by the linear forms L_i(X)=X_i for i<r and L_r(X)=X_1⊕…⊕X_(r−1). Under the null, read L_i on a fresh independent label at every position. Under the alternative, with probability ε use *one common uniform label* at every position, and otherwise use independent labels as in the null.

Every proper subset of the r forms is linearly independent. Thus every proper subword has **exactly identical law** under null and alternative. The full alternative density relative to the null is exactly
```
1 + ε (-1)^(Y_1+…+Y_r).
```
Indeed a common label produces the uniform even-parity subspace, and independent labels produce the full uniform cube. One parity bit detects the entire gap: TV=ε/2. For r=3 the reads are x,y,x⊕y on a four-label board; all three pair-overlap traces are zero. This is the same binary dependency as the [tetrahedral face XOR](rule90-tetrahedral-xor-tournament-dyadic-flat-seams.md) at r=4, not a claim that Rule 90 or consecutive primes implement the experiment.

## 2. Marked versus unmarked loss: same single-packet TV, different Fisher information

Independently retain each read with probability d. For marked erasure, an incomplete packet is uninformative because every proper marginal is unchanged. Complete packets occur with probability d^r, so TV is ε d^r/2; the score variance at ε=0 is d^r. For unmarked replacement, replacing a read by an independent fair bit multiplies the parity character by d in conditional expectation. The output likelihood is 1+ε d^r χ, where χ is the parity character. TV is again ε d^r/2, but score variance is d^(2r). For half retention on a triple this is TV ε/16 for both, with information 1/8 vs 1/64. The reason the information ratio does not show up in single-packet TV is that erasure produces rare full-strength evidence while replacement produces a small bias on every packet. For n independent copies the marked experiment has N∼Bin(n,d^r) usable parity bits of bias ε/2, with N observed; the unmarked experiment has n bits of bias ε d^r/2.

## 3. General finite higher-order score

For p on an arbitrary finite label set, set f_i(x)=1[x=i]/p_i−1. The canonical order-r kernel in the one-common-label mixture is
```
H_r(x_1,…,x_r) = sum_i p_i product_t f_i(x_t).
```
This follows by expanding the density of the common-label law, sum_i p_i product_t (1+f_i(x_t)); the order-1 terms vanish. The order-2 term is the earlier partner kernel. With independent per-coordinate read operators C_t, let G_t(i,j)=<C_t f_i,C_t f_j>. Then the projected order-r kernel has squared norm
```
sum_(i,j) p_i p_j product_t G_t(i,j).
```
The expansion is orthogonal by coordinate centering, so this also prices distinct order-r position sets without covariance. For uniform labels in a finite vector space over F₂ and linear-character reads, each read retains its subspace of characters, and the above variance is a count: the number of tuples of one nonzero retained character per position whose sum is zero. A minimal dependency can therefore be seen at a specified order while all proper groupings of those reads miss it. This is an exact common-label model, not a claim that a Pólya repair process supplies a large higher-order score at its critical scale.
