# An n-report tournament cut bank with one possible alias per marked difference

[Gauss's compression result](https://github.com/eliottcassidy2000/math/commit/cb6bb852203dbe8f715b7ae6d7dec064a71c4068) gives 2n−1 XOR reports for an exact all-pairs bank by a union bound, even though no physical arc can simply be dropped. [Hadamard's joint star law](https://github.com/eliottcassidy2000/math/blob/186e8300223e0959281fe8bee00b4fe921621512/research/hadamard-tournament-joined-star-carry-law-and-module-fibres.md) shows that star reports capture only special incidence constraints. There is an explicit **n-report** bank with a different and sharply controlled error: after naming the symmetric difference of two masks, there is at most one unordered alias, and its existence is given by one trace bit.

## An exterior-product calculation

Index a tournament on n vertices by 1,…,n. For a membership vector x∈F_2^n, write C(x) for its outgoing-cut indicator, indexed by **unordered** pairs with the known orientation used in the definition. On pair {i,j}, if i→j then C(x)_(ij)=x_i(1+x_j); otherwise exchange i,j. For any nonzero u,

    C(x+u)+C(x)=C(u)+B_u(x), 
    B_u(x)_(ij)=u_i x_j+x_i u_j.

In particular B_u does not depend on the tournament orientations. Its kernel consists exactly of 0,u: choose a coordinate with u_i=1 and use all pairs involving i. The ambiguity before an actual comparison is therefore a single affine (n−1)-dimensional family for each named difference u, with unordered pairs parameterized by x modulo u.

Choose any F_2-basis a_1,…,a_n of F_(2^n). Report the n coordinates of the field sum that sends physical pair {i,j} to a_i a_j²+a_i²a_j. Denote this linear report map by Φ, and abbreviate X=Σ x_i a_i and U=Σ u_i a_i. Then

    Φ(B_u(x)) = U X²+U² X = U³ ((X/U)²+X/U).

Over F_(2^n), z↦z²+z has kernel {0,1} and image the trace-zero hyperplane. (Its image lies there by the invariance of the absolute trace under squaring, and sizes coincide.) Thus Φ is injective on each B_u subspace. The bank separates *all* pairs with that difference **from each other**, though the unique pair reported as zero need not be a true collision.

## Exact trace certificate for false collisions

For each u ≠ 0 let

    τ(u)=Tr(Φ(C(u))/U³) ∈ F_2.

If τ(u)=1 then no pair with that marked difference aliases. If τ(u)=0, the alternatives (X/U=z,z+1) from the quadratic fold equation give the same **one unordered pair**. If u marks a nonempty module, exactly one true collision already exists by the [module bijection](./tournament-shared-carry-module-profile-and-rank-three-separation.md); it has τ(u)=0 and there can be no false collision with that u. For nonmodules, a trace-zero answer always represents a false collision. Hence the exact failure count is the number of nonmodule masks with trace zero; there are no failures left to test within each fixed-u class.

This is an explicit partial compressor, not a claimed n-report exact solution. It records less than the physical edge list and makes the surviving aliases into a named list rather than an uncontrolled cloud. A universal lower bound of n−1 on the size of any exact linear compressor is also immediate in this formulation: for u=all ones, C(u)=0 and B_u is the entire ordinary binary cut space, so no nonzero vector in that space may fall into the compression kernel. In fact exactness forces full rank n−1 on every B_u with u a module, including each single-vertex physical star. The n-report bank satisfies all those rank conditions at once.

The field calculation here reuses an exact relational mark across compared selections; it neither reconstructs arbitrary edge patterns nor assumes a distribution of prime gaps.
