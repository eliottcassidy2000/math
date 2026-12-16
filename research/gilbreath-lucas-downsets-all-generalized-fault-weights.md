# The Lucas downset formula extends from minimum distance to every generalized weight

The [unequal downset result](https://github.com/eliottcassidy2000/math/blob/1de1d9fbeb46f24da3e10d593280c6763e19b72f/research/gilbreath-lucas-aligned-block-erasure-and-physical-lie-distance.md#different-downward-closed-low-read-sets-in-each-high-block) computes the smallest physical support of one nonzero pending-coefficient tuple. The same footprint argument computes the smallest support of an entire k-dimensional subspace of pending differences. That is the sharp test for whether physical erasures can hide k independent directions simultaneously.

Write V_s for the independent coefficient carrier of the low monomial s, with one coordinate in each high block a. Each surviving block reads a low downset T_a. For a coefficient subspace W_s⊆V_s write supp(W_s) for the high blocks where at least one vector of W_s is nonzero. For fixed whole-block erasures (allow their T_a to be empty), the exact k-th weight is
```
min over (W_s ⊆ V_s) with Σ_s dim W_s = k :
    Σ_a | ⋃_(s : a in supp(W_s)) {t∈T_a : s⊆t} | .
```
The union is essential. Use the original coefficient space even when some directions are fully erased: a weight zero then really means k input directions can already disappear. On an injective physical read, this is the ordinary generalized Hamming weight.

## Lower bound by filtered leading coefficients

Take an arbitrary k-dimensional subspace U of coefficient tuples. Order low monomials lexicographically. Filter U by the largest monomial permitted, and let W_s be the image of the s-th filtration step under the coefficient map at s. Its kernel is the preceding step. Thus Σ dim W_s=k.

In block a, if a lies in supp(W_s), some member of U restricts to a scalar polynomial there with leading monomial s. For every retained t containing s, multiply that polynomial by the monomial t minus s. It has leading monomial t: at the first differing lex bit where a lower term has lost a one from s, the multiplier is zero at that bit, so the lower term cannot catch up. Terms outside the downset vanish identically on its read points. The coefficient at t stays one, and the distinct leading terms are independent by the triangular evaluation transform on T_a. All these products are functions supported on the physical support of U in block a. Select one for each t in the displayed union. Their number lower bounds that block's support; summing gives the result.

## Equality and why separate code distances do not suffice

For chosen W_s take the direct sum of those spaces as independent monomial coefficients. Its support in high block a is exactly the displayed union, since one may use a single nonzero monomial coefficient at a time. This proves equality, including the earlier k=1 result.

Already with one low bit and two complete high blocks, consider a constant coefficient supported only at the first block and an x coefficient supported only at that same block, versus at the second block. The two individual carrier distances and dimensions agree in both cases. The joint two-dimensional support takes **two cells** in the first model and **three** in the second. The difference is the incidence of their high supports, not a new coefficient weight.

For an adversary that may also erase e whole blocks, one can subtract the e largest block-union counts for each candidate family (W_s) before minimizing. With r further adversarial physical-cell erasures, k independent invisible directions exist exactly when the resulting weight is <=r: erase a minimizing union, and conversely any unseen subspace must have its entire support erased. This statement prices the pending XOR model and makes no assumption about which tuples are prime-realizable.
