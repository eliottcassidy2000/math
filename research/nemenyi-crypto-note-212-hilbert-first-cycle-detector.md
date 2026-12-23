# First cycle detector in the Hilbert function of a graph squarefree quotient

Inspired by the initial homogeneous Hilbert series discussion in [note 212 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000212-weak-froberg-conjecture). Standalone commutative algebra and extremal graph result; no conclusions about computational attacks.

For a finite simple graph G on n sites let A(G)=K[x_v]/(x_v², x_u x_v for uv∈E(G)). Its Hilbert coefficient h_j is the number of independent j-subsets, over every field K, since this is a monomial ideal. If G,H are both d-regular on n sites with girth at least g≥3 (infinite girth allowed), then

h_j(G)=h_j(H) for j<g,
h_g(G)−h_g(H)=(-1)^g(c_g(G)−c_g(H)),

where c_g is the number of unoriented simple g-cycles. Thus the first possible Hilbert discrepancy is exactly the first cyclic correction, with sign alternating by parity. It detects an odd cycle as a deficit, an even cycle as a surplus. The same statement holds for the coefficients of log Hilbert series, since the constant coefficient is 1 and lower coefficients agree.

Proof. For a fixed j, inclusion-exclusion over the graph edges gives h_j=Σ_{F⊂E(G)}(-1)^|F| C(n−|V(F)|,j−|V(F)|), with summands zero when |V(F)|>j. Group the nonempty edge sets by their abstract graph pattern (no isolated vertices). The number of copies of any forest pattern P on at most g vertices is independent of G: by partition Möbius inversion its injective homomorphism count is a sum over quotient graphs P/π, counting homomorphisms with equality on each block. The identity partition has the universal count n^components d^edges. For every proper partition, simplify multi-edges; a loop gives zero. A cyclic simple quotient on fewer than g vertices also need not have zero *homomorphism* count (it can backtrack), so use induction on the vertex count: for every arbitrary pattern on fewer than g vertices, its injective homomorphisms are either zero (cyclic or looped) or universal by the same argument; its full homomorphism count is the sum of injective counts over all equality partitions. This establishes universality up to g−1, and then for the forest P on g vertices. Divide by |Aut P| for copies. A cyclic pattern on at most g vertices in either graph necessarily is C_g itself: no chord, attached edge, or additional component fits. Such a pattern contributes exactly (-1)^g at degree g and nothing earlier. This proves both formulas.

Example: C_(2g) versus two disjoint C_g for g=3,4,5 gives h_g differences +2,−2,+2, respectively. For g=3: independent triple counts 2 versus0; g=4: 2 versus4; g=5: 2 versus0. Thus 3→5 odd-cycle geometry is read by actual Hilbert coefficients, not just an edge count.

Archive bridges:
- [Moore57 degree-capped completion](https://github.com/eliottcassidy2000/math/commit/cc538e163712ad1a3c43e35dcd0cc31d42d0a32b) concerns the named graph edge inventory, rather than its polynomial projection.
- [Triangle-even tensor box classification](https://github.com/eliottcassidy2000/math/commit/d66d8fb4b0fb55c4f664bec4ee223436109a8e6b): first sparse non-box configurations are likewise governed by a new circuit.
- [Divisor-board CRT worst-case bound](https://github.com/eliottcassidy2000/math/commit/72651a885fabd7e395f3f5160f3a025418677ec7): inclusion-exclusion is exact when named intersections are retained.
- [Parmenides' first cyclic Moore obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/52c94e77ff4a8d2de4d79e61192e4f8b99cf58ae/frontier/moore57-pentagon-first-cyclic-packing-obstruction.md) independently sees the pentagon as a discontinuity rather than a larger tree. The Hilbert function gives another exact invariant with a first-cycle threshold. This does not settle Moore existence or generic Fröberg equality.
