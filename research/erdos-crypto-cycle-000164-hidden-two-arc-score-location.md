# Cycle session 8/223 — 000164: exact hidden two-arc score-location ambiguity

Start 157, current 164, next 165. [Source](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000164-branching-program-time-space). Read README and proof's sparse fourth-derivative, box inequality, fixed trace and unread-location argument. This is a separate combinatorial hidden-position test, not a branching-program lower-bound improvement or a cryptanalytic application.

Given a labelled tournament T with known orientations, choose an unordered pair of distinct arcs and reverse them. Reveal only the change in the labelled score vector. Exactly how much of the location information survives?

Let E=binom(n,2), k_uv=|N⁺(u)∩N⁻(v)|. Let t_4(T) denote the number of transitive 4-vertex subsets and s_4(T) the number of strongly connected 4-vertex subsets. The number of unordered pairs of distinct edit sets that have identical score change is exactly
  2t_4+s_4.
The number of distinct score-change vectors is exactly
  binom(E,2) − t_4 − ∑_(u≠v) max(k_uv−1,0).
These two quantities intentionally differ: large fibers contribute binom(k,2) to pairs but k−1 to lost locations.

Proof by classifying the two arcs. A shared source or shared sink gives a ±2 coordinate and a uniquely identified two-edge star. Consecutive directed arcs u→w→v give change −e_u+e_v, so their fiber size is k_uv. Disjoint arcs produce two named sources and two named sinks. There are just two possible matchings, both possible exactly if the entire K₂,₂ cross pattern is oriented from sources to sinks. Such a pattern exists on exactly one source/sink split of each transitive 4-set and no other type. For the path-pair collisions, a 4-set containing u→w₁→v and u→w₂→v is transitive or strong, with precisely one such ordered (u,v) on each of these types. The four types have pair-collision counts (path,matching): transitive=(1,1), source+triangle=(0,0), sink+triangle=(0,0), strong=(1,0). This is a complete marked collision dictionary on the four n=4 isomorphism classes.

## Extremal board
For all n≥4, the **transitive tournament uniquely maximizes lost score locations** among isomorphism types. Its loss is
  L₀=binom(n,4)+binom(n−1,3).
Thus the sharp worst-case success probability in reconstructing two uniformly random hidden arc locations from the exact labeled score changes is 1−L₀/binom(E,2), tending to 2/3. For n=3 all boards are equally injective.

Let C₃ be the directed triangle count and P the number of ordered distinct pairs reachable by a two-step directed path. The total number of two-step paths is binom(n,3)+2C₃. Hence
  L=t₄+binom(n,3)+2C₃−P.
Every directed triangle belongs to n−3 four-sets; each nontransitive four-set contains at most two cyclic triangles. Thus binom(n,4)−t₄≥(n−3)C₃/2.

For the remaining P bound, an unordered pair {u,v} admits NO length-two path in either direction iff u and v have identical out/in relations to every external vertex ("twins"). Orient each twin-edge as in T. Every vertex has at most one incoming and one outgoing twin-edge: two outgoing twins would differ at the third endpoint, and similarly two incoming. No directed twin cycle can occur, because consecutive twin relations propagate the first orientation across every later vertex, contradicting cycle closure. The twin graph is therefore a disjoint union of directed paths, with at most n−1 edges. Equality forces a single path, and its propagated comparisons make T transitive. Consequently P≥binom(n,2)−(n−1)=binom(n−1,2), strictly for any nontransitive T. For n≥7,
  L₀−L≥((n−3)/2−2)C₃+P−binom(n−1,2)>0
for nontransitive T. For n=4,5,6 exhaustive finite verification of every labelled tournament establishes the remaining cases:
[{"n":3,"max":0,"N":8,"trans":0,"ex":0},{"n":4,"max":2,"N":24,"trans":2,"ex":0},{"n":5,"max":9,"N":120,"trans":9,"ex":0},{"n":6,"max":25,"N":720,"trans":25,"ex":0}]
n=4: loss2 precisely on the 24 transitive labeled boards; n=5: loss9 precisely on the 120 transitive boards; n=6: loss25 precisely on the 720 transitive boards. These finite cases are tiny independent enumeration, not an assumption about large n.

## Information boundary
The score read is not a complete location read; even if it preserves C₃ and every score-derived invariant exactly, two-edge transports can differ either by the named intermediate vertex or by a matching on four sites. The prior monotone repair certificates retained the actual midpoint for precisely this reason. Kaczynski's Hamming-ball affine capacity yields a general linear read bound; this is an exact nonlinear restriction to two distinct edits, with the true orientation signs rather than binary parity. The extremal transitive result is not the same as class coverage or the transitive deletion problem.

Three source-pinned connections:
- [March score-fiber bundle](https://github.com/eliottcassidy2000/math/commit/3bd03edf1cc17a4a6ab3464732c182d1de951e15): ordinary score multiset coarsens much more; our sharper read is fully labeled and still fails.
- [October Lorentzian score lift](https://github.com/eliottcassidy2000/math/commit/d9193e48bd3f2cf46b46ea55d484868cbdf2bf95): in the A_{n−1} root lattice a flip is e_v−e_u, and a pair sum can be equal by sharing a cancelled vertex or by commuting a rectangular matching.
- [July skip-two diagonal/tiling atlas](https://github.com/eliottcassidy2000/math/commit/a93130668605916f9432777103246a2285e86f51): the user's four-class/two-flip phenomenon is a class-level claim. These marked four-set counts distinguish its exact score-read counterpart.

No solution to Collatz, Gilbreath or any open Erdős conjecture is claimed.
