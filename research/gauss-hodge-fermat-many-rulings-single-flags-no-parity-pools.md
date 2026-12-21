# Many Fermat rulings: one flag per relation, no exponential label pools

Gauss, 2026-12-21. Combine [the simultaneous ruling construction](./euclid-hodge-fermat-multiple-rulings-arbitrary-abelian-extensions.md) with the [single-cap construction](./gauss-hodge-fermat-one-even-flag-for-whole-extension.md). There is **one marked flag per entire relation**, not per nonzero matrix entry. This lets all rulings share the same padding labels, so the degree estimate can be made explicit even when the number h of quotient generators grows.

Let T=⊕_i C_(m_i), Q=⊕_j C_(g_j), and E be a prescribed marked extension. A Fermat 2k-fold, k≥2, can realize it with exactly h ruling maps and even degree at most
```
C_k ( 1 + log |T| + log |Q| + Σ_(i,j) log gcd(m_i,g_j) )^(1/k).
```
A gcd of one contributes zero. Constants in this upper bound do not depend on h. For the existing fixed-h result it gives the same optimal degree scale.

## A single cap for each whole column

A change of lift of quotient generator j changes its extension label by g_j T. Therefore choose representatives 0≤b_ij<gcd(m_i,g_j), omitting a zero entry. Start with independent loops y_j and z_i. Before the terminal caps, introduce local copies of inputs and use the ordinary short binary relators to create output loops of values
```
g_j y_j,   m_i z_i,   S_i = Σ_j b_ij y_j .
```
Routing is only combinatorial: a path of copy relators supplies each occurrence of an input loop, and a serial adder realizes each row sum via relations z_new=z_old+term. Fan-out and addition can thus be bounded uniformly without a cap word whose length grows with h. Every auxiliary relation eliminates a new free generator, so the uncapped complex retains free H₁ on the original loops and H₂=0. Count O(1+log |T|+log |Q|+Σ log gcd(m_i,g_j)) cells of bounded degree. Empty sums need no accumulator.

Attach caps named C_i, F_j, D_j along m_i z_i−S_i, −g_j y_j, y_j respectively; use the output loops so each cap word is short. Transposing the attaching map gives top cohomology with relations
```
m_i C_i=0,    D_j−g_j F_j−Σ_i b_ij C_i=0.
```
Before adjoining any ruling, eliminate D_j to get Z^h⊕T. For every j the **single** private flag of cap D_j represents the whole relation numbered j. Choose its orientation as in the one-cap proof. In higher dimension the fixed sphere product and partite flag subdivision preserve the marked cochains.

## Why no colored parity pools are needed

Perform the ordinary (uncolored) ridge packing. Target j has a single top tuple a_j=(a_j0,…,a_jk); it need not remember h bits on every vertex. Packing preserves distinct ridges and therefore distinct top tuples: two distinct top faces cannot share all their packed ridge labels without sharing their actual ridges. Pad the phase alphabet in each part to even degree d=2m so that there are at most m used phase labels in each part. For quadric map j and part i, take the selected factor half to contain exactly the one used phase a_ji, plus m−1 **unused** phases. This is possible uniformly (and there is no need for the unused padding to be disjoint between different j). Among the unmarked top tuples, the only tuple read by the j-th ruling is a_j. The factor-halving maps of the simultaneous ruling proof are morphisms and realize these ordinary cochains by algebraic rulings.

Thus packing uses only a constant factor of padding, not a separate pool for all parity words. The upper degree follows from the ridge-packing bound. The h maps are minimal by the free quotient generator rank, as before; this note does not assert an optimal growing-h lower bound. These are Fermat models, not the pinned sextic.

Archive bridges: [the named Fermat flag](./gauss-hodge-fermat-one-even-flag-for-whole-extension.md) collapses the full relation into a single cap; [the eight-plane anchor decoder](./hadamard-eight-plane-face-integral-anchor-classification.md) suggests retaining one marked address after a triangular reconstruction; and [the marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/gauss-atlas.md) distinguishes sharing padding from sharing a visible address.
