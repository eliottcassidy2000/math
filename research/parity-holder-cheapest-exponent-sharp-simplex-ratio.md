# The worst low-tilt exponent gap is a weighted simplex

[The principal-partition exponent law](https://github.com/eliottcassidy2000/abstract-structures/blob/676df2a885e51c978d867a281678e4eba1911be1/research/parity-holder-low-tilt-exact-exponential-gap.md) compares the cheapest nonzero word cost d to the least cost per shortened dimension beta. Here is the **sharp rank-only ratio**, with an exact test when even one generator type is absent.

For a binary code C of rank r with positive named support costs, put

    d = min_(0≠c in C) a(supp c),
    beta = min_(0≠U≤C) a(supp U)/dim U.

These are exactly the two exponents under common scaling of the costs. Ignore zero columns and merge parallel columns by adding their costs. Then

    d/beta ≤ r/(2−2^(1−r)).

Equality holds exactly when all nonzero types of F₂^r are present with equal total costs, i.e. a weighted simplex. For r≥2, if at least one nonzero type is absent, the sharp stronger bound is **d/beta≤r/2**, attained on an affine half-simplex. In particular there is no rank-independent stability that forces near-extremizers to occupy almost all types.

## One average on each support and one absent Fourier coordinate

Every nonzero coordinate of a j-dimensional shortened subcode U belongs to precisely 2^(j−1) of its nonzero words. Hence 2^(j−1)a(supp U)≥(2^j−1)d. Divide by j: (2−2^(1−j))/j is strictly decreasing in j, so the first bound follows. Equality requires j=r and all nonzero word costs equal d.

Represent each generator type v by its total cost W(v), with W(0)=0, and write A=Σ_v W(v). For a nonzero parameter u let e_u=L(u)−d≥0 where L(u) is the support cost of word u. The Fourier transform of W at u is A−2d−2e_u. At v≠0, inversion gives

    W(v) = 2^(1−r) [d−Σ_(u≠0) e_u (−1)^(u·v)].

Thus equality in the rank-only ratio is equivalent to uniform nonzero type costs. If one type is absent, the sum in the bracket equals d there, so Σ e_u≥d. Averaging all words gives A≥2d. For a proper j<r subcode the earlier average already gives a(supp U)/j≥2d/r, since r 2^(2−r)≤2 for r≥2. This proves the missing-type bound even if the minimizer is a proper shortening.

For sharpness take equally weighted columns on v·u_0=1 for a fixed u_0≠0. They span F₂^r. The u_0 word has cost A, every other nonzero word has cost A/2, and the full code attains beta=A/r=2d/r. This has only 2^(r−1) types but its ratio approaches the full-simplex optimum in relative terms. The bounded gap uses genuine missing types, not the number of physical repeated columns.

## Another bound when the simplified matroid has few missing ranks

For h distinct types with nullity q=h−r, one also has d/beta≤q+1. Indeed each shortening to its actual support S is the kernel of a restriction of a q-row parity-check matrix. Greedily remove a circuit of the remaining check columns (size at most q+1), until the remaining kernel is zero. The circuits are physically disjoint and each carries cost at least d. The shortening dimension falls by at most the number of columns removed, so a j-dimensional shortening supplies at least j/(q+1) such circuits. This bound is rank-independent at fixed nullity; the single circuit case illustrates why it should be used alongside, not in place of, the simplex bound.

## Archive bridges

- [Code-constrained arithmetic boxes](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/05-knowledge/results/free_bits_seven_fiftysix_20261028/THEORY.md) keep the valuation-parity column at each named prime. Here merging parallel types preserves their total weight, but omitting a genuinely distinct type changes the optimal exponent ratio.
- [The ternary hyperplane selector test](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/research/erdos151-ternary-direction-hyperplane-cut-gate.md) uses direction tests to retain frequencies not visible in an unmarked count. Here the exact absent-column conclusion comes from evaluating a Walsh coefficient, not from counting rows.
- [The guarded ternary Ferrers clock](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/05-knowledge/results/guarded_ternary_ferrers_decimal_metagraph_collatz_20261209.md) distinguishes an actual missing address from a coarse report. The affine half-simplex shows that nearly identical cost exponents can conceal a large missing part of the physical type space.

This prices the relative low-tilt error of a random-sign certificate. It is not a cancellation theorem for the actual arithmetic signs.
