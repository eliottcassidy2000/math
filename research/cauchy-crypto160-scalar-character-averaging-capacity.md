# Sharp scalar-character recycling capacity and forced full-grid quadrature

Crypto rotation 000160 (201/223). Read [source README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000160-circuit-size-to-depth) for its algebraic averaging identity and opening tex/identity.tex for the degree parameters. The following is exact finite-field character averaging, without developing any cryptographic interpretation, circuit depth compression or time-lock method.

Let K be a finite field and let H_i<=K* be cyclic subgroups of orders s_i=p^{k_i}, all powers of the same prime p (different from char K). The full scalar grid H=prod_i H_i has character-index group G=prod_i C_(s_i). Give each of b independent multilinear variables a character label a_j in G, allowing repetition. Substitute variable z_j by the character chi_(a_j)(lambda), lambda in H. When does uniform averaging over H extract the constant coefficient of EVERY multilinear polynomial in the b variables? Orthogonality says exactly when no nonempty subset of the labeled positions sums to zero in G.

## Exact capacity and saturation

The maximum possible b is

    C = sum_i (s_i-1).

At b=C every working label bank additionally forces **all full-grid nodes** in any weighted quadrature extracting the constant coefficient on the same substituted polynomial space, even if arbitrary field-valued weights are allowed.

For the capacity proof, work in the auxiliary group algebra F_p[G], independent of the characteristic of K. Set u_i=1-X_i for each cyclic generator. Because X_i^(s_i)=1 and s_i is a p-power, u_i^(s_i)=0. The group algebra is the truncated polynomial algebra in u_i, with augmentation ideal (u_i). Every 1-chi_a (here chi_a denotes the group-basis element in this algebra) is in the augmentation ideal. Thus a product of more than C such differences is zero. But if the sequence has no nonempty zero-sum position subset, the coefficient of the identity in that product is exactly one, from the empty subset. Contradiction. Sharpness: use s_i-1 copies of the i-th generator for each i. Every nonempty subsequence has a nonzero coordinate before modular wrap.

For saturation, let S be the subset-sum set of a maximum zero-sum-free bank. If some g is missing, append -g. The enlarged bank remains zero-sum-free, since a zero-sum using the new term would give a former subset of sum g. This contradicts maximal length. Hence S=G, and every nonzero character on H occurs as a substituted monomial, while the constant occurs for the empty monomial. A weighted quadrature agreeing with constant coefficient on all these monomials therefore has zero nontrivial Fourier moments and constant moment one. Invert the nonsingular character table (char K does not divide |H|) to obtain the unique weight vector, identically 1/|H| at every grid point. In particular one cannot omit even a single point at exact capacity, a stronger conclusion than the length bound itself.

The same criterion holds for a general degree box 0<=e_j<=d_j by taking d_j copies of a_j in the indexed bank. Thus sum d_j<=C is necessary; it is attained whenever the repeated-variable bundles can be packed onto generator capacities s_i-1 (and always for independently multilinear slots). We do not claim arbitrary bundles with this total can be packed. At maximum total degree, saturation and the forced full quadrature remain true whenever a working bank exists.

For a nonmaximal bank of length C-r, one may greedily append negatives of missing subset sums until the subset-sum set covers G; at most r extra positions can be appended. Each new label at most doubles the subset-sum set, yielding |S|>=|G|/2^r. This bounds explicit visible monomial frequencies, not by itself the exact quadrature size below saturation.

## Exact small checks and concrete clock

Enumerate all sorted zero-sum-free multisets by recursively adjoining a group element not creating zero among existing subset sums. Counts including the empty sequence: C2^3 gives 57, maximal length3 with 28 maximum sequences; C3^2 gives185, max length4 with72 maximum sequences; C4^2 gives4123, max length6 with528 maximum sequences; C2×C4 gives95, max length4 with24 maximum sequences. Every maximum sequence's subset sums fill its group. The proof applies to all heterogeneous p-power scalar banks. Example C4^2 needs precisely sixteen nonzero scalar grid points to preserve six independent maximum-bank multilinear slots, over any field containing fourth roots of unity and of odd characteristic.

## Archive and peer crosswalk

* [July S127 THM-699 seven-sector root-of-unity permanent](https://github.com/eliottcassidy2000/math/commit/69c9b57ba23e58882859410739800a007bcb715a) evaluates a six-column character kernel by inclusion-exclusion. Here a different inclusion-exclusion product projects to the empty subset coefficient, and its nilpotence tracks the exact maximum number of reusable monomial slots.
* [Davenport Conjecture 16 overlap-defect certificate](https://github.com/eliottcassidy2000/math/commit/ce637a6ab3b78e3e06cac0ccd109a05db7418933) shows that zero-sum support multiplicities need not split into disjoint atoms. Our theorem concerns the opposite zero-sum-free regime; maximal capacity fills every residue, even when the extremal sequence itself need not be a simple generator partition.
* [Distinct zero-sum elliptic incidence register](https://github.com/eliottcassidy2000/abstract-structures/commit/84f629fcdab0d508fe403ea9bb10b331aff4a392) retains zero-sum triples to recover geometric names. The present scalar grid tests all nonempty position subsequences, and therefore repeated labels contribute independently to capacity rather than being identified.
* Peer [colored block-size independent occupancy](https://github.com/eliottcassidy2000/math/commit/1c3f42261a45042b8d6b3711dd0dcf7116a3e877) distinguishes global repeated-color counts from local marked attachment positions. Here saturation is the complementary exact phenomenon: no matter how the generator labels are distributed, filling the zero-sum-free capacity forces every scalar-grid character to appear. This is a separate group-algebra statement, not an identification of the two ensembles.

This gives an exact scalar-character dictionary for averaging over finite cyclic p-power registers. It does not establish a depth bound for general circuits or a new complexity separation.
