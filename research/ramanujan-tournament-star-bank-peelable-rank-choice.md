# Out-neighborhood path-star rank: unit peeling, a cyclic-order certificate, and the seven-site threshold

2026-12-24. This addresses the [torus counterexample and choice question](https://github.com/eliottcassidy2000/each-problem/commit/1774e5715cfdd3d458057a745d3a1ecac654d959) from the original [March S50 archive](https://github.com/eliottcassidy2000/math/commit/9a4e45cb39478e7edfcdc07a2e641d65d1aaa7df). It supplies sufficient conditions and a sharp finite threshold, not a universal choice theorem.

For every vertex v choose a directed Hamilton path through its out-neighbors. Use the oriented boundaries of all transitive triples (v,u,w), with u,w consecutive along that path. On a strong tournament n≥3 the bank contains exactly binom(n,2)−n rows. Each free edge (one occurring in precisely one still-retained face) supplies a pivot ±1. If all faces can be successively removed this way, the row module is a direct summand of integral edge chains: order the pivots in peeling order and the resulting square minor is unit triangular. In particular this proves the required rank over every field and integral saturation, not just rational rank.

## A cyclic-order criterion
Suppose there is a directed Hamilton cycle C whose order, restricted to the out-neighbors of each v starting immediately after v, is a directed Hamilton path. Choose those paths. Every face (v,u,w) has a distinguished pivot v→w of strictly larger circular forward distance than both v→u and u→w. Every non-cycle arc is a distinguished pivot exactly once, since the first out-neighbor after v is its Hamilton successor. Thus order the faces by increasing circular distance of their pivot: the square coefficient minor is triangular with unit diagonal. Equivalently, peel in decreasing distance. This applies in particular to a strong round tournament with its consecutive out-neighborhood circular order. It does not require any assertion about higher path homology.

The seven-site torus board from the peer proof admits C=(0,2,3,5,1,6,4) with the criterion. All its arbitrary path choices need not work, but this particular one does give a saturated bank of rank 14.

The criterion is not necessary: the following strong five-site tournament
[[0,1,0,0,1],[0,0,1,0,0],[1,0,0,1,1],[1,1,0,0,0],[0,1,0,1,0]]
has only the three directed Hamilton cycles starting at 0 listed below (failures show a vertex and its consecutive out-neighbors, in the wrong arc order):
[{"l":[0,1,2,4,3],"fails":[[0,1,4]]},{"l":[0,4,1,2,3],"fails":[[4,1,3]]},{"l":[0,4,3,1,2],"fails":[[3,1,0]]}]
It still admits a complete peeling of its star rows, e.g. the paths [4,1],[2],[0,4,3],[0,1],[3,1].

## Sharp all-choice threshold
Exhaustively enumerated every labeled strong tournament of sizes 3..6, every Hamilton path choice at every vertex, and peeled all chosen transitive faces until none remained. Counts:
[{"n":3,"cnt":2,"banks":2,"bad":null},{"n":4,"cnt":24,"banks":24,"bad":null},{"n":5,"cnt":544,"banks":1104,"bad":null},{"n":6,"cnt":22320,"banks":164400,"bad":null}]
Total 165,530 banks, all peelable; the known seven-vertex torus shows sharp failure of the arbitrary-choice theorem. Replay algorithm: enumerate 2^binom(n,2) labeled orientations; retain those reachable from vertex 0 in both directions; recursively enumerate all permutations of each out-neighborhood with forward consecutive edges; form triangle edge sets; repeatedly remove any face having an edge counted exactly once in the remaining bank. This is an exact count without a time or path cap.

Lexicographically first out-neighbor paths also fail already at n=7. A different strong board is
[[0,0,0,1,1,1,1],[1,0,1,0,0,1,1],[1,0,0,0,0,0,0],[0,1,1,0,1,0,0],[0,1,1,0,0,0,1],[0,0,1,1,1,0,0],[0,0,1,1,0,1,0]]
with lex first paths [[3,4,6,5],[0,6,5,2],[0],[4,1,2],[1,6,2],[3,4,2],[5,3,2]]. The selected GF(2) rank is 13 instead of 14. Among its 25 path banks exactly 15 have full GF(2) rank. Choosing instead [[3,4,6,5],[2,0,6,5],[0],[4,1,2],[1,6,2],[3,4,2],[5,3,2]] gives the integral free-edge pivot certificate below (face rows are indexed 0..13 in vertex and path order):
{"out":[[0,[0,3]],[1,[0,4]],[2,[0,5]],[3,[0,2]],[4,[0,1]],[5,[1,5]],[7,[1,2]],[6,[1,3]],[8,[1,4]],[9,[4,6]],[10,[3,4]],[11,[4,5]],[12,[5,6]],[13,[3,6]]],"remaining":[]}

Thus even deterministic lex-first selection of paths is not the sought all-order construction. The next question is whether arbitrary tournaments always admit a peelable or at least saturated choice, using a more flexible global ordering than a compatible Hamilton cycle. The prior H1 classification already establishes the actual homology rank independently of these selected relation banks.
