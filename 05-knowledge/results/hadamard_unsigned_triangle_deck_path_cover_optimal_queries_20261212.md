# The unsigned triangle deck determines all induced path-cover counts

For a tournament T on fixed labeled vertices, record one bit on each named triple: is it a directed triangle? The reconstruction theorem of [Boussaïri, Ille, Lopez and Thomassé, *The C3-structure of the tournaments*](https://doi.org/10.1016/S0012-365X(03)00244-9) says that two tournaments with the same bits are related by finitely many interval inversions. Here an interval (module) M has uniform contacts from each external vertex, and inversion reverses precisely the arcs internal to M. We use their theorem for the fiber; the following count bijections and query lower bound are consequences.

## Reverse every visit, not just the first one

For a directed path, reverse the order within each maximal consecutive run of vertices in M. All internal arcs of each run reverse. The two boundary contacts remain valid because each outside vertex has uniform contacts with M. This works for zero, one, or arbitrarily many visits, and the set of run positions is unchanged, so the map is an involutive bijection between the paths in the two boards. Restricting the board to a named subset preserves the interval property, so the argument holds for every induced Hamiltonian count. For an ordered path cover it works independently on each slot without changing any slot's vertex set.

For a cyclic word that meets both M and its complement, reverse each maximal cyclic run in M. The operation is independent of the representative chosen up to cyclic rotation and retains all boundary contacts. Cycles wholly in M are reversed entirely; cycles outside M are kept. This proves the same conclusion for mixed path–cycle packings, retaining all named piece supports, all piece lengths, and the singleton counts. Arbitrary independent vertex substitutions also preserve these conclusions. First invert the expanded M (still a module); then invert each replacement block inside it to restore its original internal board. No restriction on the replacement tournaments or their sizes is necessary.

It follows that the two functions on tournaments
1. the entire unsigned triangle deck and
2. the entire named induced Hamiltonian profile,
have exactly the same fibers. The reverse implication is immediate since on a triple the Hamiltonian count equals 3 for a cycle and 1 otherwise. This is an exact compression of the *information content*, not a faster algorithm for counting generic Hamiltonian paths.

## Sharp local-query lower bound: all triples, even adaptively

Suppose a query names a triple and returns its cycle bit. Even to compute only the full-board Hamiltonian count, a deterministic exact algorithm must make all binom(n,3) queries in the worst case. Answer zero to every query. If A is any unqueried triple at termination, then both of these completions agree with the transcript:
- a wholly transitive tournament, with Hamiltonian count 1;
- one directed triangle precisely on A, followed by all other vertices in a transitive order with every arc pointing out of A, with Hamiltonian count 3.

This also gives the same worst-case lower bound for zero-error randomized queries. For randomized algorithms with error at most ε<1/2 on each input, run the all-zero input and couple it to each isolated-triangle completion with the same random bits. On that coupling, different outputs can occur only if the algorithm queries the selected triple. Since at least 1−2ε of the coupled outputs must differ for each chosen triple, the expected number of distinct queries on the all-zero input is at least (1−2ε) binom(n,3).

The earlier [signed rooted circulation chart](https://github.com/eliottcassidy2000/math/blob/e72a854a032a94a654815b32d255fb798543c479/05-knowledge/results/hadamard_tournament_fold_probe_parity_20261212.md) uses only quadratic many readings but each is richer: on transitive triples it retains the sign rather than returning zero. The all-zero transcript construction explains exactly why replacing the richer readings by binary ones at the same addresses cannot work in general.

## Signed rooted queries: quadratic and nearly tight even adaptively

Fix the reference r. For a nonadaptive bank of signed circulations through r, every pair i,j outside r is necessary. If (r,i,j) is omitted, use a transitive tournament with i,r,j consecutive in that order and reverse only i→j. This creates a directed triangle, hence changes the Hamiltonian count away from 1 (a nontrivial strong component has a Hamiltonian cycle and its rotations are distinct Hamiltonian paths). Of the rooted queries, only (r,i,j) changes. All binom(n−1,2) rooted readings are sufficient by the centered chart.

In the adaptive case, take any fixed transitive input with r in an interior position. Every nonconsecutive pair i,j of the total order outside r can be flipped to create a directed triangle while changing only its one rooted reading. Thus any deterministic exact algorithm on that input must read at least binom(n−1,2)−(n−3) rooted triples: precisely n−3 adjacent pairs avoid r. These bounds give the quadratic-versus-cubic worst-case query separation even for adaptive exact algorithms. The next paragraph gives the subsequently obtained exact adaptive bound.

### Exact adaptive bound (seminar correction)

[The subsequent seminar proof](https://github.com/eliottcassidy2000/math/commit/a75e481c7ad36d61a9363aae3b91c4dddbd11ff2) closes the additive gap above. All cyclic rotations of a transitive order have the same rooted chart. For any prescribed unqueried pair i,j not containing the root, take a rotation in which i,j are nonconsecutive in the linear order: if they are adjacent in the circular order, cut between them so they become the endpoints. Now reverse their arc. The result has a directed triangle and differs from the original chart at just the selected rooted reading. Consequently a deterministic exact algorithm must inspect all binom(n−1,2) signed queries on every transitive transcript. The same statement holds for zero-error randomization; the coupling argument above gives the bounded-error lower bound (1−2ε) binom(n−1,2).
