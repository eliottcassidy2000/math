# Sharp local factor-cut sparsification after keeping the common fresh output

The [three-factor Lean interface](https://github.com/eliottcassidy2000/absolute-shtuka/commit/5655c40b6cf1ebaeb7110c69330531c04d4568d0) keeps one fresh polynomial and its independent memberships in all factors. On a **fixed** common finite presentation, there is an exact dimension-sensitive upper bound on how many factor cuts can be needed. It bounds a local certificate, not a way to discard factors globally from the Lean theorem.

Let L_f⊂R^n, R=Z_p, be the lattices of admitted lifts of the **same** fresh coefficient tuple for the factors. For modular tests these all contain p^N R^n for some N; each L_f is obtained after projecting out its own existential witness slots. Set L=∩_f L_f. Write Q=L^∨/R^n, where duals use the usual fraction-field pairing. Then **at most dim_Fp(Q/pQ)≤n factors** already give exactly L. This preserves the complete simultaneous output image, not only a particular scalar, and works with mixed precisions.

Indeed L^∨=Σ_f L_f^∨: applying duality to the right side gives precisely the intersection, and these full lattices are reflexive. The images of all L_f^∨ generate Q. Choose a basis of Q/pQ drawn from those images, and pick a factor for every basis element. The chosen modules generate Q by Nakayama (alternatively iterate Q=pQ modulo the chosen submodule, then use nilpotence of p on Q). Their dual sum contains R^n, hence is already all of L^∨. Redualizing proves the claim. Existing upper-cut rows common to every factor may be included on the base side of the same argument; then replace R^n by the dual of that common admitted lattice.

## Arbitrarily many cuts can be essential, and hide an arbitrary digit gap

Take n coordinates (x_1,…,x_(n−1),z), target depth h≥d≥1, and check every equation at depth h+d:
```
x_i = 0                        for i=1,…,n−1,
sum_i x_i + p^h z = 0.
```
The full lift image of the marked scalar z mod p^h consists exactly of multiples of p^d, while **every proper subset** of the equations lifts every possible z. If the final equation is missing set all x_i=0. If x_i=0 was dropped, set that x_i=−p^h z and all other x_j=0. With none dropped the last equation requires p^d|z. Thus the n-cut upper bound is sharp already for scalar output, and watching every proper intersection cannot detect even an arbitrarily large missing digit range.

The local choice of factors can vary wildly with p. Even n=1 over Z, taking separate cuts p_i Z for distinct p_i makes one cut essential at each p_i and requires all corresponding factors to preserve the lattice over the whole prime window. So the local bound does not provide a uniform, prime-independent factor subset or bound its witness height.

This is the lattice-side counterpart to the [fixed-row precision criterion](https://github.com/eliottcassidy2000/math/blob/eb9ca021ad9513ba0656a7d2d48d5c306124843c/research/ramanujan_project11_mixed_precision_fresh_membership_equalizer.md). The original Witt chart and its actual subset sizes still have to be identified.
