# Linear-in-ratio lower bound for planar cubic weighted crossover boxes

2026-12-22. This complements the independent planar cubic dyadic crossover constructions of [Erdős](https://github.com/eliottcassidy2000/math/commit/81a135fb334ce092a0fbc79f05ab5ccbacaaa400), [Shannon](https://github.com/eliottcassidy2000/math/commit/216314b3e4d09b9d688593ac76be2ab6ac40daf6), and [Kaczynski](https://github.com/eliottcassidy2000/math/commit/ce9f2317c08d57976543da5221e73fd410a720f1). Their reduction is for the weighted balance relaxation. Here is a matching *order of growth* lower bound, irrespective of the choice of internal denominations or routing. It explains why polynomial weights in the source reduction are more than a convenience.

## Setup and theorem

Let a finite directed acyclic graph be embedded in a disk, with four degree-one boundary terminals A,B,C,D in this cyclic order and all remaining vertices in the interior, of undirected degree at most three. Each directed arc has a positive real weight, and a configuration selects an arc either at its whole weight or not at all. Conservation is imposed at interior vertices. The external directions are A,B inward and C,D outward, with weights U,V,U,V respectively (reflection or rotation gives the other ordering). Assume two configurations exist:

- A to C alone, carrying U, with both B,D off;
- B to D alone, carrying V, with both A,C off.

No hypothesis about the both-active word or uniqueness is needed. Write R=ceil(U/V), assuming U>=V.

**Theorem.** There are at least 4R-2 interior vertices. More specifically:

1. Every directed B-to-D path P in the second configuration contains at least R distinct entrance vertices and R distinct exit vertices for paths in the first configuration; these sets are disjoint and all are interior.
2. At least R-1 vertices outside P have two outgoing edges in the first configuration, and at least R-1 different vertices outside P have two incoming edges.
3. If I is the set of arcs active in both configurations, then sum_{e in I} w_e^2 >= U V. In particular at least R arcs are active in both.

The bound applies to any real positive weights. If U/V=2^r, the lower bound 4*2^r-2 grows exponentially in the difference of the binary exponents. The existing O(U/V) constructions are therefore asymptotically optimal in the entire subcubic planar acyclic disk-gadget class, even without parsimoniousness. We do not claim the exact optimal constant.

## Proof

A nonnegative flow on a finite DAG with a single source and sink decomposes into finitely many positively weighted directed source-to-sink paths, whose weights sum to the total flow and whose edge loads equal the specified flow. One elementary proof: extend any positive edge backwards and forwards until the source and sink; subtract the minimum residual weight along that path. Conservation at each internal site guarantees an extension, and each subtraction removes at least one positive edge. In particular every edge of the B-to-D configuration weighs at most V.

Fix one path P in the B-to-D decomposition. Each A-to-C path Q from the first decomposition touches P, since the endpoints alternate on the boundary of a disk (Jordan curve separation, closing P along either boundary arc). The intersection is internal. Directed simple paths through a common internal vertex of degree at most three share an incident edge, since each path uses two of its at most three edges. Any common edge is traversed in the same direction.

The first intersection of Q with P is an entrance vertex: an off-P incoming edge and an outgoing P edge. Indeed Q does not start on P, and the two incident P edges consist of one incoming and one outgoing; with degree three there is no second off-P edge for Q to leave on. At the last intersection Q enters along P and exits along an off-P outgoing edge. A vertex cannot be both an entrance and an exit because that would require both extra edges. The total weights of Q paths first entering at one entrance are bounded by the capacity of its outgoing P edge, at most V. Consequently at least ceil(U/V) entrance vertices are used. The same argument using incoming P edges gives at least R exits. These vertices are all distinct, proving 2R interior vertices on P.

Take the directed union of the portions of all Q paths from A up to their first entrance. It is connected, has A as sole source, and has exactly the used entrances as sinks. All its other vertices are outside P. In any connected acyclic directed graph of maximum outdegree two, if s vertices have outdegree zero and t have outdegree two, then |E|-|V|=t-s>=-1. Thus t>=s-1>=R-1. Neither A nor the entrance sinks can have outdegree two in this prefix union, so these are interior vertices outside P. Apply the same argument in reverse to the union of the suffixes after last exit, obtaining at least R-1 interior vertices outside P having indegree two. At maximum undirected degree three, none can coincide with a prefix vertex having outdegree two. Summing gives 4R-2.

For the quadratic intersection identity, decompose both flows, with Q path weights alpha_i and P path weights beta_j. Every pair (Q_i,P_j) shares at least one arc by the same disk crossing and degree-three argument. Therefore

    U V = sum_{i,j} alpha_i beta_j
        <= sum_e (sum_{i:e in Q_i} alpha_i)(sum_{j:e in P_j} beta_j)
        = sum_{e in I} w_e^2.

The final equality uses the whole-weight binary selection convention. Since every shared edge weighs <=V, at least ceil(U/V) shared edges are necessary. The quadratic bound can be stricter if shared edges have weights below V. It is valid even if the two decompositions use quite different internal paths. This makes literal the difference between named terminal information and hidden internal transposition.

## Consequences and archive transfers

- A polynomial-in-log(U/V) replacement for an arbitrary binary-encoded degree-four crossover is impossible under these disk, degree-three, DAG and whole-weight assumptions, even if auxiliary weights are arbitrary reals. This is not a claim against all reductions: one could use a different embedding, higher degree, internal positive circulations, or a different source compiler. The existing polynomially bounded source weights are sufficient for NP-hardness.
- The quadratic inequality also holds for ordinary capacitated fractional flows if the product of the actual two flow loads replaces w_e^2. It is a weighted analogue of a forced shared arc rather than an independent-disjoint-path assertion.
- [March S271 translucent tournament permutohedron](https://github.com/eliottcassidy2000/math/commit/47f9435010ef44e921bd735bd9066e08deedac49): adjacent-score neutral flips realize the adjacent transposition geometry. Sending one lane through R neighbors requires R literal interactions here even though identities at the boundary are preserved; the theorem gives a geometric capacity version of that inversion count.
- [June S1 ordinal staircase/shuffle interaction types](https://github.com/eliottcassidy2000/math/commit/ec2abf33e046b1bf7be9decdabd78b33715dac5f): distinguish crossing, nested and disjoint tile endpoints. The alternating type is precisely the hypothesis enabling the Jordan-curve charge. The nested type has no corresponding lower bound, since one can use two uncoupled parallel routes. No conclusion about the open ordinal partition conjecture.
- [July S127 dyadic diagonal/Schur split](https://github.com/eliottcassidy2000/math/commit/f95fc893bfc1c16ee5dd531f28eeb9ecd2143485): separate the repeated equal-denomination doubling chain from off-diagonal additive triangles. In the crossover, the unavoidable cost is proportional to the ratio 2^r, not r, and survives even if arbitrary internal denominations are allowed. This is a different, rigorous geometric obstruction to compressing a dyadic chain, not a transfer of the lonely-runner result.

## Remaining questions

Determine the exact minimum vertex count for a parsimonious, four-word independently transmitting disk box, beginning at ratio 2 and 4. The existing constructions show linear upper bounds; the 4R-2 lower bound uses only the two singleton lifts. The both-active lift might impose additional topological charging constraints. Whether allowing directed cycles can compress a high-ratio box without introducing hidden zero-terminal solutions is another distinct question. No genuine tournament split-table realizability result or open Erdős conjecture is asserted here.
