# Exact tuple-mixing equivalence for connected tournament Walsh modes

**PROVED.** Read [crypto-notes 196, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000196-symmetric-group-diameter/README.md). It improves the symmetric-group diameter bound via tuple mixing and character multiplicity. We give a precise structural dictionary between the tuple walk and the connected part of the tournament Walsh representation. This is not an improvement of the diameter exponent.

Let P be any probability-weighted average of vertex permutations on n vertices, acting unitarily by relabeling. For a representation U write rho(U) for the operator norm of P on the orthogonal complement of the group-invariant vectors (take the ambient group to be S_n or A_n consistently). Let T_t be the permutation representation on ordered t-tuples of distinct vertices. Let C_k be the span of tournament Walsh functions indexed by nonempty connected simple graph supports of at most k edges, ignoring isolated vertices. Let W_≤k allow arbitrary supports of at most k edges, including the empty one.

For 6≤k≤n−1,

    rho(C_k) = rho(T_(k+1)),
    rho(T_(k+1)) ≤ rho(W_≤k) ≤ rho(T_min(2k,n)).

These identities are true for any walk, not just a conjugacy-invariant one. The connected subspace gives a literal t-point mixer using at most t−1 edges, and at k=n−1 the full regular walk appears inside the connected Walsh register. No need to treat all 2^C(n,2) tournament states separately.

## Proof

An edge sign relative to the increasing label orientation changes sign if relabeling reverses that orientation; Walsh monomials transform by a permutation of supports times that sign. For each graph F on v nonisolated vertices, its support orbit gives precisely the induced signed representation of the setwise stabilizer of F. Its isolated-vertex permutation group S_(n−v) acts trivially. More explicitly, choose a reference orientation of F and send the basis vector of any injection i:V(F)→[n] to its oriented Walsh monomial. This is equivariant and surjective onto that orbit space (normalizing yields an isometric embedding of the adjoint). Thus this subrepresentation occurs inside T_v. Restricting to invariant complements is legitimate since intertwining maps preserve invariants and their complements. The tuple spaces nest isometrically by pulling back along coordinate truncation, with uniform probability inner products.

A connected k-edge support has ≤k+1 vertices, proving the upper bound for C_k; an arbitrary support has ≤2k vertices, proving the last inequality. A tree on t=k+1≥7 vertices with one degree-three vertex and branches of lengths 1,2,t−4 has trivial automorphisms: the degree-three vertex is unique, and the three distinct branch lengths force every branch and every vertex fixed. This tree has k edges, and its oriented support orbit identifies bijectively with ordered injections, with signs absorbed by transporting the single reference orientation. Its Walsh orbit is therefore exactly T_t as a representation. This proves the lower bound and equality. In fact the entire matrix of P on this one orbit, and its traces of all powers, are unitarily equivalent to the tuple operator.

## Exact graded character for arbitrary permutation

If permutation g has cycle lengths l_i, the generating polynomial sum_k tr(g|W_k) z^k is

    product_i (1+z^l_i)^floor((l_i−1)/2)
              × product_(i:l_i even) (1−z^(l_i/2))
              × product_(i<j) (1+z^lcm(l_i,l_j))^gcd(l_i,l_j).

Each fixed support must be a union of unordered edge-orbits. An orbit contributes 1+sign·z^length. Between two cycles no orientation reversal can occur on return, and there are gcd orbits of length lcm. Inside one cycle the circular-distance orbits have lengths l_i, except at the even antipodal distance, where the pair returns reversed at length l_i/2. This gives the formula. Setting z=1 recovers the ordinary fixed-tournament character. At z=−1 it counts fixed points of relabeling composed with converse, since converse multiplies degree k by (−1)^k. The polynomial vanishes there unless every nontrivial cycle length is 2 mod4 and at most one fixed point occurs. All 5912 permutations on 2..7 vertices were checked against direct signed edge-orbit enumeration, coefficient by coefficient.

## Archive and peer

* [Connected Lyndon tournament/even-graph pairing](tournament-lyndon-even-graph-primitives.md): the invariant space is the trivial-representation portion of this dictionary; we retain the nontrivial orbit modules and their exact relaxation behavior.
* [Walsh shape cutoff](../05-knowledge/results/weil_tournament_walsh_exact_quotient_shape_cutoff_20261211.md): Hamilton-active modes use degree-two supports; the asymmetric-tree module shows why these do not encode the entire tuple mixing spectrum.
* [Burnside perturbation spectrum](../07-reflections/burnside-perturbation-deep-structure.md): the ordinary character at z=1 forgets all degree layers, and our signed polynomial keeps those layers, including even-cycle antipodal cancellations.
* Peer [binary-nilpotent tournament classification](https://github.com/eliottcassidy2000/math/commit/01b9e9ecb1272bca8a72ba054260b70cfc7cf6be): global synchronous convergence differs from every-face unique sinks; here a single connected support orbit carries the whole global tuple spectrum, while unmarked invariant counts do not.

No claim that character traces alone determine mixing for an arbitrary walk, nor that a smaller connected degree cannot attain the same norm for specific walks. The Babai, Chan–Pak, and Collatz conjectures remain open.