# The sharp one-rank register budget knows the smallest nontrivial orbit

[Gauss’s projective bound](https://github.com/eliottcassidy2000/math/blob/555d7bf6e4c70c6321eac413eb9bf0e2e356489d/research/grassmann_linear_rank_probe_sharp_orbit_budget_20261214.md) is sharp for arbitrary elementary abelian p-actions, whose nonfixed orbits may have size p. If every nonfixed orbit instead has size at least p^r, the exact dimension-independent obstruction threshold becomes

    Θ_m(r) = 1+p^r+p^(2r)+…+p^(mr).

More precisely, fewer than Θ_m(r) inclusion-maximal proper stabilizers guarantee a degree-m coefficient field for the single augmentation-rank fixed-point read. There is an action with exactly Θ_m(r) such stabilizers, all its orbits of size p^r, for which **no** degree-m coefficient field works for that rank identity. This extends the sharp result for r=1 without using any particular Grassmann chart.

## Choose one coordinate at a time

Let V be the F_p-dual of the acting elementary abelian group. The one-rank criterion from the [generic augmentation theorem](https://github.com/eliottcassidy2000/math/blob/fd4b11acd7cd9dd888133a1391fd4b8bed89c0df/research/grassmann_generic_augmentation_single_rank_fixed_read_20261214.md) is that the coefficient map f:V→F_(p^m) not vanish identically on any stabilizer annihilator W. It suffices to keep the annihilators of the maximal proper stabilizers; each has dimension at least r.

View f as m scalar linear functionals. A uniformly chosen **nonzero** functional on a d-dimensional ambient space misses a particular s-dimensional W with probability

    (p^(d−s)−1)/(p^d−1) < p^(−s) ≤ p^(−r).

If h<Θ_m(r), then h≤p^r Θ_(m−1)(r). The expected number of spaces missed by the first scalar functional is strictly less than Θ_(m−1)(r), unless there are none to begin with. Choose a functional attaining that bound and keep only the missed spaces. Their own dimensions have not changed. Induct for the remaining m−1 coordinates, starting with Θ_0(r)=1, for which an empty list needs no probe. The resulting m-coordinate map detects every subspace. The usual generic-rank argument now supplies the fixed-point identity.

When the stabilizer bases are explicitly given, the functional choice can also be found deterministically by conditional expectation rather than enumerating all p^d functionals. As its coordinate prefix is fixed, count completions annihilating each W by linear elimination, subtracting the zero completion when allowed, and compare the p possible values for the next coordinate. This is polynomial in p, ambient dimension, and the supplied family size; it is a construction bound, not a promise that deriving all stabilizers from large permutation matrices is inexpensive.

## Sharp obstruction from projective lines over the extension field

Let K=F_(p^r), and put V=K^(m+1) regarded as an F_p-space. Take for the W family **all one-dimensional K-subspaces** of V. They are r-dimensional over F_p and number Θ_m(r). Any F_p-linear scalar functional on V has form

    x ↦ Trace_(K/F_p)(a·x)

for a unique vector a∈K^(m+1), by nondegeneracy of the trace pairing. For m such functionals there is a nonzero v in the common kernel of their m underlying K-linear forms, as there are m+1 coordinates. The whole K-line Kv is therefore killed by every scalar coordinate of the candidate probe, regardless of its choice of F_p basis in the degree-m field.

Realize these annihilators by taking one orbit of P/W^⊥ for each line, where P is the additive F_p-dual of V. Every stabilizer has the same codimension r and the orbit size is p^r. On the undetected orbit the augmentation probe has zero first-order class. By the [elementary abelian rank-variety criterion used in the rectangular-chart proof](https://github.com/eliottcassidy2000/math/blob/38b95a5834453195252cbd4a1fe61578f03fac39/research/grassmann_rectangular_linear_rank_optimal_coefficient_register_20261214.md), it cannot have all Jordan blocks of size p there, so its rank is strictly below the required (p−1)p^(r−1). No other orbit can exceed its own required maximum rank, hence the lost rank cannot be offset. This attains the obstruction threshold. For m=1 it is the sharp p^r+1 family given by extension-field spread lines, and for r=1 it is the earlier projective point bound.

The finite extension in the sharp family is used to organize the stabilizer geometry; it is not a replacement for marked arithmetic gluing. This is a sharp worst-case budget for the single augmentation-rank identity and does not assert a canonical frame over Spec(Z).
