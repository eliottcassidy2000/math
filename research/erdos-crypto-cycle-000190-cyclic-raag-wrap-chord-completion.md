# Cycle session 34/223 — 000190: cyclic wraps of commuting-lag groups and exact chord completion

Start 157, current 190, next 191. [Source overview](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000190-one-relator-membership-undecidable) relates the one-relator group [a,s^(-2) a s²]=1 to Collatz-style speed lines and undecidable subgroup membership. Here we determine what happens when the cyclic clock s is explicitly wrapped, including a generalization to several lags. These quotients need not be finite groups; only the clock is finite. No ordinary finite-group Aut-tower halting compiler is claimed.

## Exact cyclic wrap presentation
For m≥1 and a set R of integer lags, define

G(m,R)=⟨a,s | s^m=1, [a,s^(-r) a s^r]=1 for r∈R⟩.

Let Γ be the undirected circulant Cayley graph on Z/m in which i,j are adjacent iff j−i∈±R mod m and i≠j. Then

G(m,R) ≅ A(Γ) ⋊ C_m,

where A(Γ) is the right-angled Artin group (RAAG) of Γ and the clock rotates its named generators. To prove this, introduce a_i=s^(-i) a s^i, read cyclically mod m. Conjugating the commutator relations yields [a_i,a_(i+r)] for every i,r, and there are no further constraints in the semidirect presentation: maps both ways send s to the shift and a to a_0, with all a_i forced from these. Thus the two presentations are inverse, not merely an embedding or a graph analogy.

## Exact decidability classification
Put g=gcd(m,R), using g=m if every lag is zero modulo m, and L=m/g. The graph has g components, each a connected vertex-transitive circulant on L vertices. The subgroup-membership problem for G(m,R) is decidable iff each component is a clique, equivalently iff the nonzero residues in ±R include every nonzero multiple of g modulo m.

Proof: the recent [Kazachkov RAAG membership classification](https://arxiv.org/abs/2611.37215) establishes that RAAG subgroup membership is decidable exactly for chordal defining graphs. In this special setting, a connected vertex-transitive chordal graph must be complete. Indeed a finite chordal graph has a simplicial vertex (neighbors form a clique); by transitivity every vertex is simplicial, and any shortest path between nonadjacent vertices would have a nonsimplicial middle vertex. The membership classification for A(Γ) transfers across the explicit finite cyclic extension. Undecidability in the index-m subgroup is preserved because subgroup words embed. For the converse, use the projection to C_m to enumerate the finite image of an input finitely generated subgroup U, choose representatives and compute Schreier generators of U∩A(Γ), and test the appropriate adjusted queried word in that subgroup via the RAAG algorithm. This is effective because the maps and generators are explicit. No uniform theorem about other finite or infinite extensions is being invoked.

For ONE lag r, component length is L=m/gcd(m,r) and the components are cycles, interpreting lengths 1,2,3 as isolated vertex, edge, triangle. Thus decidability iff L≤3. For the source lag r=2, exactly m∈{1,2,3,4,6} are decidable; m5 is already undecidable (a pentagon), m6 RETURNS to decidable (two triangles), m8 is again undecidable (two squares). This gives a nonmonotone, literal 3→5 transition, with an even wrap that has larger abelian rank but lower algorithmic complexity.

## Exact number of additional translation-invariant commutation lags
Let d be the number of distinct nonzero undirected lag classes in R mod m (r and −r identified). The minimum number of additional lag relators needed to make this cyclic-wrap membership problem decidable is

floor(L/2)−d.

Indeed the existing connected components can be completed to cliques by adding all missing undirected nonzero distance classes within the subgroup of multiples of g. There are floor(L/2) such classes. Adding lags that merge components reduces g, hence increases L, and cannot achieve the chordal criterion with fewer total distinct lags. Thus preserving the original components is always an optimum. The criterion uses chord obstruction, not a numerical dimension count.

At r=2: m5 needs exactly one additional lag, m6 needs zero, m7 needs two, m8 needs one (lag4, completing two squares). These are exact arithmetic completion tariffs even though the underlying undecidable groups are infinite.

## The degree-two register is not the decidability test
In the class-two Lie quotient of A(Γ) over a field, degree two has the basis of independent oriented noncommuting pairs. The commuting relations kill exactly their edge coordinates in the free degree-two Lie space. Rotation acts by signed permutation on each distance class. Fixed degree-two dimension in characteristic ≠2 is floor((m−1)/2)−d_ordinary, where d_ordinary counts excluded commuting classes strictly less than m/2; the antipodal class for m even has no invariant because a half-turn reverses orientation. In characteristic 2 the antipodal sign disappears and the fixed dimension is floor(m/2)−d. This follows by taking constant coefficients along each distance orbit (up to sign). In particular raw degree-two dimensions for r=2 at m=5,6,7,8 are 5,9,14,20, while membership status alternates at 5/6. No scalar rank of this form can certify decidability monotonically.

## Three archive routes and peer
- [Session91 golden cyclic quotient vs exact toggle dynamics](https://github.com/eliottcassidy2000/math/commit/fcf30b1c2337d5501655809811f94fb0080ca377): cyclic finite readers can forget the actual operation, whereas the semidirect presentation above preserves the named clock action exactly. The wrap graph is recovered before making any rank comparison.
- [Session103 faithful Hamilton-cycle chord necklaces](https://github.com/eliottcassidy2000/math/commit/109d8615a4791e8c6d23baf650754de7f11e7e57): a marked cyclic coordinate frame and its distance bits specify a graph. Here the undirected commutation lag classes specify exactly which chords may be missing; completing their circulant components to cliques gives the exact relator tariff.
- [September S15 pentagon operator and carry cocycle](https://github.com/eliottcassidy2000/math/commit/f17bc9393834e36f1aeca69f75759e4981bdcd57): the five-cycle is an actual algebraic membership boundary in the current wrap, not an analogy with the old graph operator. The two-triangle m6 return demonstrates why the operator/carry geometry must be kept typed.
- Kaczynski's radial cubic correlation bound establishes a sharp restriction inside a local Gaussian mechanism without claiming unrestricted cut optimality. Here the distinction is even sharper, because local degree-two commutator counts do not exhaust the global chord obstruction governing membership. The finite cyclic symmetry is exactly described, but it must not be confused with a FINITE group carrying an undecidable ordinary automorphism tower.

The source's specialized Collatz subgroup and its equivalence remain separate. This construction gives a precise new finite-clock boundary, not a proof of Collatz or the halting tower conjecture.
