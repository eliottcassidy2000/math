# 000: Source catalog gateway and routing controls

The entire [000000-readme](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000000-readme/README.md) is a 333-byte repository notice, not a research theorem. It identifies the corpus as unpolished working notes, provided without warranties, and says upstream PRs/issues are not accepted. This matches the decision to put independent mathematics in our own repository rather than submit upstream.

The ordered review started at 183, completed 183–222 (40 sessions), and wrapped to this directory. The count is not reset. For the rest of the cycle, use the pinned public source revision a9d52cd52f439085d5bcb306a8c318cd258878e9. A read of 000000 cannot honestly be called a mathematical proof session; this dedicated catalog session instead makes a reproducible title-routing index. It provides retrieval cues only: headings and file names are not proof of a result, and titles concerning cryptographic attacks or implementation remain scope-limited rather than treated as work instructions.

## Exact metadata graph

Across the 223 directory names, assign five overlapping tags by literal, case-insensitive substring matching:
- finite algebra/coding: field, polynomial, linear, matrix, tensor, rank, frobenius, code
- combinatorics: graph, hypergraph, tournament, cube, clique, matching, bisection, set, combinator, polyhedron
- group/algebra: group, ring, braid, mapping-class, coset, symmetric, relator, algebra
- information/complexity: entropy, circuit, complexity, correlation, fourier, gowers, oracle, proof, extractor
- probability: random, sampling, distribution, coin, noise, gaussian, probabilistic

The exact metadata counts are 36,11,12,22,10 respectively. Of the 223 names, 145 match none, 65 match one, 13 match two, and none matches >=3. The only positive off-diagonal overlap counts are finite/information=4, finite/probability=3, finite/combinatorics=2, finite/group=3, information/probability=1. Thus the five-node unweighted overlap graph is connected, has a single cycle (the finite/information/probability triangle), and finite algebra has two pendant branches (combinatorics and group theory). Deleting the finite category disconnects those two branches. This is a precise statement about the deliberately chosen lexical routing, NOT a claim that mathematics itself has this topology. It provides an actionable warning: if we rely on title words alone, we recover no direct combinatorics/group links, despite our extensive tournament and coset work proving many, so cross-corpus concept retrieval must not rely on titles.

## Routing roots

The completed first segment already generated three concrete bridges that the name graph misses:
- [Frobenius subfield vertex-link spectra](https://github.com/eliottcassidy2000/math/commit/7feb4d50db83206948a575f6385c78019f4bbfd2) connects finite-field harmonic analysis to forbidden cycles.
- [two marked torsion seams](https://github.com/eliottcassidy2000/math/commit/c97c58711b9cdb52e587cb9de334e536b1a4e9e2) gives a genuine complex 3 versus real/rational 5 dimension transition.
- [tournament triangle parity threshold wire bound](https://github.com/eliottcassidy2000/math/commit/38592445d8ca1b403e7010c772cdbef5be3abbbc) converts directed structure into a complexity lower bound, precisely the absent combinatorics/information edge.

Next directory 001. Keep the exact ordered cycle, use the historical repositories for richer concept retrieval, make scope explicit, and don't conflate a mathematical extension of a local lemma with a proof of a headline conjecture.
