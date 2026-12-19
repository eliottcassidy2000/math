# A finite integral splitting test for any number of binary filtrations

[The triple distributivity defect](./absolute-shtuka-three-filtration-boolean-gluing-defect.md) separates numerical rank data from geometric splitting over a field. Even when it and every higher rational obstruction vanish, an integral frame can still fail. The exact additional test for ordinary free lattices over a PID is a family of quotient torsion tests. This is about the lattice part of the dictionary, not Frobenius-compatible gluing and not a definition of an absolute shtuka.

Let V be finite free over a PID R, and A_i saturated submodules. For a subset S of the marked indices let U_S be the intersection of the A_i for i in S, with U_empty=V. Let K_S be the sum of U_T for all strict supersets T of S. The following are equivalent:

1. There is one basis of V in which every A_i is spanned by a subset.
2. The family splits over the fraction field and every K_S is saturated in U_S.

Necessity follows by labeling the vectors of an adapted basis by their membership masks. For sufficiency, take a free complement W_S to K_S inside U_S. Such a complement exists because saturation over a PID makes U_S/K_S free. Descend from large to small subsets: U_S is the sum of W_T for T containing S. In particular all W_T span V. Over the fraction field, the dimension of W_S is the dimension of the exact-mask block of any rational adapted basis. These dimensions sum to rank V, so the map from the direct sum of the chosen W_S to V, already surjective, has zero kernel after tensoring with the fraction field. A submodule of a free module has no torsion, hence the kernel is zero integrally. A basis from these complements gives (1).

For R=Z, compute the Smith factors of the matrix of K_S inside U_S. Every nonzero factor must be one. All intersections U_S are already saturated in V, so the rank of the columns cannot drop in U_S modulo p for any prime p. Without rational splitting these same torsion checks are not sufficient: over a field they are vacuous and the triple defect may remain.

## A local version and the missing flag

Assume rational splitting. An equivalent test is: at every prime, the reduced marked family splits and reduction commutes with all marked intersections. To see sufficiency, compatibility identifies the reduced U_S with the actual intersections. Their dimensions equal the rational ranks. In a split family, those dimensions determine the exact-mask ranks by inclusion–exclusion, so every reduced K_S has the rational dimension of K_S. This is precisely the absence of a nontrivial Smith factor. Necessity follows immediately from a common integral frame. Only finitely many primes can obstruct the original Smith checks.

The second condition cannot be dropped. In Z², take lines spanned by e1 and e1+p·e2. They split rationally and after reduction at every prime, since the two reduced lines are either distinct or equal. At p they coincide, while the integral intersection is zero. Their integral sum has index p, so no common integral basis exists.

## Arbitrarily high arity can first fail at one prime

In Z^k, k≥3, take the k−1 coordinate lines e1,…,e_(k−1), and the line spanned by

    e1+⋯+e_(k−1)+p e_k.

Every proper subfamily has a common integral basis. When the last line occurs, some e_j with j<k is missing: replacing that e_j in the standard basis by the displayed vector is unimodular, because its e_j coefficient is one. But all k lines together have determinant p. In the full test the only failing quotient is U_empty/K_empty≅Z/p; all nonempty membership intersections and their ranks survive reduction. Mod p the full family is a single dependence using every line, whereas each proper subfamily still splits.

Thus the obstruction can live at any arity and at just one bad prime, even though all proper marked pieces glue and the full intersection rank table stays unchanged. Neither an independent family after rationalization nor data of all proper restrictions certify the integral object. This differs from the [ordered Witt return obstruction](../05-knowledge/results/shannon-witt-matrix-monodromy-smith-20261219.md): we have not imposed any common transport on the adapted frame.
