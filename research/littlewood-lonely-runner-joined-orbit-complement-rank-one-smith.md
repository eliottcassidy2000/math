# The complementary orbit mask is a diagonal minus one rank-one term

This combines the [raw joined orbit law](https://github.com/eliottcassidy2000/math/blob/77f1d4ea4a4fba5d8f1bc8faff82e349fb0e91d6/research/ramanujan-lonely-runner-joined-crt-orbit-smith-law.md) with the [triangle complement calculation](https://github.com/eliottcassidy2000/math/blob/ae011759184220ec21e14323a81e9d6d6ba2e4dc/research/littlewood-lonely-runner-joined-mask-complements-do-not-saturate.md). It describes all three integer banks (bad, safe, and both), without building the full physical-mask matrix.

On the i-th column orbit, let d_i be the orbit length and q_i≥1 the number of consecutive hits in every raw row. Let g_i=gcd(d_i,q_i), a_i=q_i/g_i and b_i=d_i/g_i. Adjacent row differences, for either the safe or the bad bank, identify coordinates differing by q_i. This relation lattice is primitive. The g_i remaining basis coordinates have a primitive sum t_i. The marked raw row projects to a_i t_i, while the constant all-ones row projects to J=Σ b_i t_i. Each orbit has g_i−1 free directions not involved in any of these relations. Thus, after removing those fixed free directions:

* **Bad:** the diagonal presentation diag(a_i).
* **Safe:** the rank-one update diag(a_i)−1·(b_i)^T.
* **Both:** the bad presentation with the one additional relation J.

This is a compression of a fixed arithmetic tensor via the [marked-lattice operation](https://github.com/eliottcassidy2000/abstract-structures/main/cards/kaczynski-observation-gluing-atlas.md), not a program self-index proving termination or an absolute shtuka.

## What the complementary read repairs

Since gcd(a_i,b_i)=1, at any auxiliary prime p the element J has a generator in every nonzero cyclic p-primary component. In that p-primary direct sum, an automorphism sends J to the generator of one component of largest exponent: use the generator in that component as a basis vector and add the lower components to it, which is well-defined because their orders divide its order. Thus **both banks remove the largest exponent at each prime and leave all the others unchanged**. Equivalently they remove exactly the largest invariant factor of the bad quotient (which is lcm_i a_i). No rational direction is added in this nonempty-window family. This is distinct from the [single-interval complement repair](https://github.com/eliottcassidy2000/math/blob/64f90b1ce39f8a45bb20c879b7bb455e5b71b752/research/gauss-crt-interval-dominant-band-smith-closed-form.md), where there is only one possible torsion factor to remove.

For the safe bank alone the determinant of the compressed matrix is (∏a_i)(1−Σ b_i/a_i) by the determinant lemma. If p divides some a_i, its mod-p nullity is exactly the number of those a_i minus one: a kernel vector must have b·x=0, then be supported on those indices, and the remaining constraint is nonzero since each corresponding b_i is a unit mod p. If no a_i is divisible by p, the matrix has nullity one or zero according as the determinant vanishes modulo p. These rank statements count nonunit factors, not their multiplicities in the determinant.

## Mixed-order physical example

For the [323-column six-speed board](https://github.com/eliottcassidy2000/math/blob/77f1d4ea4a4fba5d8f1bc8faff82e349fb0e91d6/research/ramanujan-lonely-runner-joined-crt-orbit-smith-law.md), the compressed data are

    a = (1,3,3,2,2,1,1,1,1)
    b = (1,4,4,3,3,12,12,12,12).

All three banks have 26 free directions. The remaining groups are (Z/6)^2 for bad, Z/1932 for safe, and Z/6 for both. Indeed the safe compressed determinant is −1932 and mod each of 2,3,7,23 only one direction vanishes, so the finite group is cyclic. Exact integer elimination gave the same determinant. Thus the safe bank introduces primes 7 and 23 that neither the bad bank nor the combined bank loses.

These formulas apply to the consecutive-powers CRT construction and its marked complement, not arbitrary speed sets or the unrestricted Lonely Runner conjecture.
