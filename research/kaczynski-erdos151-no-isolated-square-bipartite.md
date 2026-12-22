# No isolated square can survive in bipartite fully pinched modules
2026-12-22. Follow the [radius-zero covering theorem](https://github.com/eliottcassidy2000/math/blob/ab68a9cfb936f03b488d66343743ae2b62347ac6/research/kaczynski-erdos151-radius-zero-square-pentagon-law.md) and the [cycle-rooted density refinement by Q](https://github.com/eliottcassidy2000/math/commit/7ee92017a5446261623f8e4ecd4322669d0fdc4c).

**Theorem.** In a bipartite fully pinched cubic module component of the reduced degree-nine minimum-counterexample geometry, every square intersects another square. Consequently every vertex belongs to a square, every square has at least two vertices of square multiplicity ≥2, and S≥ceil(n/3)=ceil(2m/9). In particular the vertex-disjoint square expansion equality family from the radius-zero theorem is impossible, irrespective of how its exterior spokes are glued.

## The local four-phase proof
Suppose a square has all four vertices private to it. Write its cyclic edges e_j=(j,j+1), j modulo four, and exterior spokes s_j. Each s_j belongs to no square (otherwise its endpoint j would not be private). At s_j, therefore, there are four distinct known low closers, no unmarked low arms, and one extra center. A high return would be a square through s_j, impossible.

Assign b_j=0 when the *actual* matching on e_j matches the two neighboring square edges together and the two spokes together; b_j=1 for the cross pairing. Opposite uses 1−b_j. Consider the two named returns from s_j whose first high step is into this square. If a terminal is known low, the connector/length-two middle path gives either a square through s_j (impossible) or a square through j using the terminal x and connector but not s_j. The pentagon case is impossible by bipartiteness. The second square must be the unique square through j, so x is the far square edge opposite the first step. Therefore the forward (through e_j) route is low exactly when
  b_j=0, b_{j+1}=0, b_{j−1}=1.
The reverse (through e_{j−1}) route is low exactly when
  b_{j−1}=0, b_{j−2}=0, b_j=1.
Indeed the first opposite pairing must follow the square, the second actual pairing must follow the square, and the closing connector must cross from the spoke to the terminal square edge. In particular both routes cannot be low.

If neither is low, both must hit the *same* extra center x. The two distinct middle paths from j ending at endpoints of x cannot end at different endpoints: that would form a pentagon. Equal endpoints give a square through j. Uniqueness forces this to be the original square and the common endpoint to be j+2. Since both middle edges at j+2 are used, x must be s_{j+2}. Thus both opposite first steps follow the square and both actual second steps leave it, so
  b_{j−1}=b_j=0, b_{j+1}=b_{j+2}=1.
But at the opposite vertex j+2 both incident bits are now 1. Neither of its two routes can be low, and the same double-extra rule would require both bits to be 0. Contradiction. Hence every vertex of this proposed isolated square must have exactly one low return.

That is impossible for a binary cyclic word of length four. An occurrence of two adjacent ones gives a vertex with both incident bits 1 and no low return; the all-zero word has no low return; the alternating words have no two adjacent zeros and no low return; and a word with one one gives low returns at only its two endpoints. These exhaust the remaining possibilities. Equivalently the total low-return count over the four vertices is always either zero or two, never four. No exterior adjacency or partner assumption has been made.

## Incidence charging
Every vertex lies in a square by the preceding theorem. Every square shares a vertex with another; since H is cubic, their two incident edge pairs at the shared vertex must intersect, so they share an edge and at least two vertices. Let t_v≥1 count squares through v. At least 2S incidences of vertices with squares have t_v≥2. Therefore
  4S−n = Σ_v(t_v−1) ≥ (1/2)Σ_{t_v≥2} t_v ≥ S.
Thus n≤3S, or m≤(9/2)S. A putative bipartite obstruction now has overlapping square clusters rather than an arbitrary square tiling. Equality requires each nonprivate vertex to have multiplicity exactly two, and exactly two nonprivate vertices on every square. This is a two-square seam candidate that can be treated as the next compulsory local motif.

Scope: a necessary condition for actual fully pinched components. It does not exclude nonbipartite components or prove #151.
