# Exact weighted Smith-height repair for unicyclic incidence graphs

For two depth-one primes, use the [caterpillar-splitting dictionary](https://github.com/eliottcassidy2000/math/commit/f8e0d8e2eeeded5f118f07831a4fe094358130f8) and [Littlewood's leaf-bit forest DP](https://github.com/eliottcassidy2000/math/commit/6699cbf71f91fe56d0d4bcdd3ed99ef67f7548ab). If every component of the occupied CRT incidence graph is a tree or unicyclic, exact optimal weighted splitting still takes O(∑_v deg(v)^3) arithmetic operations, with no bound on degrees or cycle length. The new global state is one bit: has the cycle been broken yet? This is for the size of the common height, not existence of the CRT row.

## Local condition and a cycle certificate

For each edge store two bits, one per endpoint: zero if the copy carrying that edge is a singleton and one otherwise. Each nonsingleton copy must have at most two nonsingleton neighbors. If the resulting graph is acyclic, this is exactly the caterpillar condition. In a connected unicyclic component, a cycle in the split graph must map to the unique original cycle: its distinct original edges form a closed trail, and all other edges are bridges. The original cycle survives if and only if at every vertex on it the two cycle edges are assigned to the same copy. Thus at least one local separation of the two cycle incidences is necessary and sufficient to establish global acyclicity.

## Local transfer with two distinguished incidences

Remove the original cycle edges and do the usual forest DP inward from the attached trees. At each cycle vertex v, condition on the four leaf bits on its two cycle edges. Accumulate choices for the attached children in the forest min-plus tally table: edges assigned locally to a nonsingleton copy are heavy if the other end is nonsingleton and light otherwise. Local singletons are already individually priced. Also condition on whether the cycle incidences go to the same copy or to two distinct copies.

To compute the minimal number of local groups at a fixed tally, force the distinguished incidences into the indicated group or groups. If either has local singleton bit, the same-copy case is impossible and the singleton costs one on its own. There are at most two designated nonsingleton groups. Reserve one additional heavy or light edge for each designated group currently of size one, trying both possible partner types. This enumeration is complete because every valid such group has at least one partner. Any group may use at most two heavies in total, so enumerate how many further heavy edges (at most two per group) it absorbs. There is no cap on light edges in designated groups. Let H and L be the remaining heavy and light counts.

- If there is no designated group, use the original forest formula: no group for H+L=0; otherwise max(1,ceil(H/2)) groups provided there are at least two edges per group.
- If there is a designated group and H=0, absorb all leftover lights in it, creating no new group.
- If there is a designated group and H>0, make ceil(H/2) new groups, pairing remaining heavies and using one light for a lone heavy when needed. This is feasible exactly if H is even or L≥1. Put surplus light in any designated group.

Try every constant-size reservation and take the least cost. Necessity follows by reading reservations and heavy allocations from a valid partition and applying the same lower bound to its remaining groups; sufficiency is the stated construction. Local weight is the vertex price times the number of copies, in addition to the attached subtree costs. The two special incidences cause only a constant-factor increase in the two-dimensional tally DP, including reconstruction.

## March once around the cycle

Each cycle edge offers four states, its two endpoint bits. The local transfer maps the incoming-edge state to the outgoing-edge state and has a tag for same-copy or separated. Fix an initial edge state, propagate along the cycle with one Boolean recording whether a separation has occurred, close the edge state and require the Boolean true. Minimize over the four initial states. This is a constant-width min-plus computation, linear in the cycle length after its local tables are built. The recovered copies form a caterpillar forest, whose edge order attains the computed optimum. Tree components retain the earlier algorithm. Depth-one local minima baseline is one copy per original occupied residue; the log excess is twice the extra weighted copy cost.

Enumerated all 123 labeled connected unicyclic subgraphs of the 3 by 3 bipartite board. At each of three weight pairs (1,1), (1,2), (3,2), enumerated the leaf bits, evaluated the local tables and enforced a cycle separation. All 369 costs match direct exhaustive edge orders. Multiple original cycles interacting through the same vertex are not handled by the single-bit argument.
