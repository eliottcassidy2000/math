# Exact one-switch arc budget with two erasures or one wrong reply

Following [the one-erasure component test](https://github.com/eliottcassidy2000/math/blob/b18fbfff9e7b77846244ed8bc009a946e626210f/research/tournament-two-switch-xor-and-one-erasure-arc-budgets.md): for n≥4, the exact number of fixed individual arc reads to distinguish a single switched vertex after two known erasures, or one adversarial wrong answer, is
```
ceil((6n−1)/5).
```
Each answer is referenced to a known labeled base tournament. A read graph G gives one codeword per vertex, the incidence vector of its star. Distance between two codewords is d(u)+d(v)−2·1_(uv edge). Distinct single switches are not global complements for n≥3. Both noise models require and suffice for minimum distance 3.

**Lower bound.** If there is an isolate then every other vertex has degree at least 3, giving at least 3(n−1)/2 edges; for n≥5 this is at least (6n−1)/5, and n=4 cannot have such an isolate. Otherwise there can be at most one leaf. Write l=0 or 1 for the number of leaves, a for the number of degree-two vertices, and b=n−a−l for the remaining vertices. Vertices of degree one or two form an independent set, and a leaf forces a degree-at-least-four neighbor. Thus the sum of degrees on the high side is at least max(3b+l,2a+l). The total degree is at least 2a+2l+max(3b,2a); for fixed a+b it is minimized at 2a=3b, giving m≥6(n−l)/5+l≥(6n−1)/5.

**Construction.** Disjoint union preserves the distance bound when each piece has minimum degree 2, or when exactly one piece has a single leaf and no isolates. Use copies of K_(2,3), each with five vertices and six reads. For residues mod 5 pick the following seed sizes and then add copies:
- 0: use only K_(2,3).
- 1: size six, K_(2,3) with a new leaf attached to a vertex of degree three (seven reads).
- 2: size seven, introduce four degree-two vertices on the three high pairs AB twice, AC once, BC once, then add high edge AC (nine reads).
- 3: size eight, introduce five degree-two vertices on pairs AB twice, AC twice, BC once (ten reads).
- 4: size four, K_4 minus an edge (five reads).

All adjacent degree sums are at least five and all nonadjacent sums at least three. The counts meet the bound by residue class. At n=3 the complete read bank itself has pair distance two, so neither fault budget is attainable without repeated reads. This result is about an individual-arc report, not an unrestricted fixed-XOR encoder or deleting entire switched tournaments.
