# Robust receiver allocation: sharp 2-to-3 list complexity threshold on one even cycle

Gauss, 2026-12-23. Extends the named segment-loop matching dictionary and Hardy's saturated multi-cycle 3-SAT reduction (Slack 1798026906.302419). Compare Le–Pfender, [Complexity Results for Rainbow Matchings](https://arxiv.org/abs/1312.7253), on maximum rainbow matchings in paths. Our decision problem asks for ALL colors, with exclusive physical candidate ownership.

**Theorem.** Robust pin allocation with at most two options per color is polynomial-time. Permitting lists of size two or three makes it NP-complete already on ONE even OR cycle, with every forbidden color constant, all lists of size at least two, no site shared between lists, and scalar freely positioned capacity at least 3/2 times requested demand.

A constant-color OR cycle forbids both adjacent sites having that color, say zero. A set of locations accepts every pin assignment if and only if it is independent in the cycle: adjacent sites can both be set zero; if none are adjacent, fill all unpinned sites with one.

With one or two candidate sites per color, use a Boolean variable for each two-option color (singleton colors pinned). For each conflict between options of distinct colors, exclude the corresponding pair of choices by a 2-CNF clause. Conflict means adjacency or coincident physical site, or any given conflict graph. The resulting 2-SAT formula is equisatisfiable; use its implication SCCs. More generally branch only on k three-option colors, giving O(3^k poly(input)) time for the mixed-choice regime.

## Exclusive single-cycle hardness with slack

Take 3-SAT with M clauses of three literal occurrences each, D=3M total occurrences (repeat literals counted separately). Ignore variables with no occurrences. For x with d occurrences create d COPY colors X_i, each with distinct candidate sites T_i,F_i. Introduce the conflict edge T_i--F_(i+1) cyclically in i. Selecting T_i forces the next copy to take T, so either all copies select T or all F. Both constant choices satisfy the conflicts. For d=1 the edge connects the two options of the same color and is harmless.

For each occurrence create its own separate CLAUSE candidate c_i, owned by its clause color; the clause owns exactly three sites. Connect c_i to F_i for a positive occurrence (respectively T_i for a negative occurrence). Thus c_i is available iff the common variable phase makes its literal true. The conflict graph has an independent transversal iff the 3-SAT formula is satisfiable: consistency edges force a common truth value, and each clause color must select a satisfied occurrence; conversely satisfying assignments choose just these sites.

The graph is geometrically simple: the consistency edges form a matching, and every endpoint can have at most one pendant clause port. The components are D paths, each on two, three, or four sites; in total 3D candidate sites. Lay these paths out consecutively on one cycle, separating every neighboring pair of runs including the last/first by exactly one ineligible site. The induced graph on eligible sites is precisely the required conflict graph. Its length is 4D=12M, automatically even. Color its forbidden edges uniformly zero. Robust pin sets are exactly independent sets. Every candidate has exclusive ownership and every list has size two or three. An allocation can be verified directly, so the problem is in NP.

There are D+M=4M named colors and freely positioned capacity 6M, producing the claimed 3/2 capacity slack. More unavailable gap sites may increase scalar capacity arbitrarily, without giving a single additional usable option. No saturation, shared dummy colors, interacting receiver components, or odd frustration is required. This is a real distinction between an arbitrary named allocation and its scalar size. The two-choice all-colors decision differs from maximum partial rainbow matching even when colors occur twice.

## Three archive splices

* [June Chang versus Specker tower verifier](https://github.com/eliottcassidy2000/math/commit/0449ccb0a3abe744cb660b7a33d47ba7ec5d6961): the same size bound can allow a deeper grammar while excluding the earlier one. Here increasing permitted candidate choices from two to three changes the exact logical language without changing receiver geometry.
* [July HYP-4226 instantiation verifier checkpoint](https://github.com/eliottcassidy2000/math/commit/b6854d79cd2b1703b1cd22fb3f0f278cf2e277fc): explicit certificates and search-hardness claims need separate treatment. Every site and implication is exhibited in this reduction.
* [March depth-width-carry obstruction](https://github.com/eliottcassidy2000/math/commit/e11da966cd2538635e38482ea1370cfc5109e58a): conflict geometry, named depth and aggregate width are different control variables. Here the 3/2-slack instance is a literal example rather than a numerical parallel.

The exact 2/3 frontier concerns the abstract named OR receiver allocation, not the physical triangle palette. The latter must impose additional geometric restrictions on candidate lists if a scalar capacity argument is to yield the conjecture. This does not establish P != NP, polynomial hierarchy noncollapse, Chan–Pak, or unrestricted Erdős 151. The sharp general incidence-nine and triangle-free incidence-thirteen theorems remain separate results.
