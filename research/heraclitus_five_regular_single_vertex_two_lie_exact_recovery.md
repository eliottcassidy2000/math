# Two bad edge reports: exact singleton recovery on any 5-regular board with a cubic factor

For G disjoint copies of a finite simple 5-regular graph on n vertices, assume it has a spanning cubic subgraph H (no connectivity requirement on H). The unknown edge word is zero or the star of a single marked vertex on one board. At most two independent physical edge reports are wrong and an edge cannot be reread. Recover the full vertex address, or declare zero. Then

    fixed = 5nG/2,      adaptive = 3nG/2 + 3.

This extends the [cubic singleton one-lie result](https://github.com/eliottcassidy2000/math/blob/6f08768cdcab281273a49e0e6a4bd5611f303b9f/research/cubic-singleton-cut-one-lie-matching-deficiency.md). For the icosahedron it gives 30G versus 18G+3, the same worst-case price as [arbitrary-cut full recovery](https://github.com/eliottcassidy2000/math/blob/6b484f7fe412defac7ad1ed5217860cd56c5cdc5/research/heraclitus_icosahedral_two_lie_full_cut_syndrome_backbones.md), but the singleton promise removes the seven-cycle syndrome and permits **any** cubic factor, even a disconnected one. No table-cell or Collatz realization is assumed.

## Why the opening needs only endpoint degrees

Read each H edge on all boards. Distinct marked stars in different boards have opening distance six, so at most one board can support a rival within distance two of the full report. If no such rival exists, declare zero. Otherwise all other boards are known zero and we can allow both lies within the selected board (ignoring lies elsewhere). This is conservative. Let t be the number of positive local opening reports and a_v the count incident with v in H. For a marked v the opening error count is t+3−2a_v, and its remaining support consists of the two unused edges incident with v. Any distinct two such pairs are different because the graph is simple.

- **t=0:** only zero survives locally. **t=1:** the candidates are zero and the two endpoints of the positive edge. Their two unused-edge pairs are disjoint. Each nonzero candidate has exhausted its lies and zero has one left. Read one edge of the first pair. If positive, one more read in that pair decides; otherwise check the two edges of the second pair, which needs both positives to beat zero. At most three extra reads.
- **t=2:** a candidate must meet both positives, so there is at most one and it has one lie left. Zero has no lies left. Reading both unused edges of that candidate decides: at least one must be positive under the candidate.
- **t=3:** zero is excluded. If a_v=3, the positives are a star and v is the only candidate. Otherwise only vertices with a_v=2 survive. There are at most three, none with a lie left. Read a separating unused edge; if there are still two, use one more. Such edges exist because the two-edge signatures are distinct.
- **t=4:** a candidate must have a_v=3. Two different cubic stars have a union of size at least five, so the candidate is unique. **t=5:** still a_v=3, and at most two vertices can have their whole stars in those five edges: three stars in a simple cubic graph have union size ≥9−3=6. No lie remains, and one unused edge separates two candidates. **t≥6:** impossible on the chosen board.

In particular, at t=3 no general cut-space or cycle syndrome is needed: this is just the degree-two subgraph of the three positive edges, with a separate star case.

## Lower bounds

Fixed detection already needs every physical edge: the word at v has five ones, so omitting any incident edge creates a zero/marked collision between radius-two balls. Full fixed recovery works: distinct vertex-star words in the same board have distance eight or ten, and zero has distance five from every star.

For feedback, follow the all-zero branch until its first legal stop. Every vertex must have queried degree at least three, or a marked star can mimic zero. Put Q=3nG/2. The all-zero branch needs at least Q reads. If it uses Q or Q+1, change only the last response, at edge e, to one. Since before e the branch could not stop, some endpoint star meets the newly queried graph in exactly three edges and contains e. That star has spent both lies, whereas zero has one remaining, so after the changed answer at least two more queries are necessary (one truthful bit can always be copied under zero). This proves the bound if the zero branch used Q+1. If it used Q, every queried degree is exactly three, and both endpoint stars survive with disjoint two-edge residual pairs. Give zero on the first additional read; at least one entire pair is still viable and can be mimicked for one further read. Then at least three further reads are needed. If the zero branch used Q+2 the same last-answer argument gives a stronger lower bound, and length ≥Q+3 is already enough. This bound allows arbitrary interleaving of boards, and it is a detection lower bound, hence also a recovery lower bound.

The factor condition is sufficient for this budget and was not shown necessary for unrestricted optimal feedback. The result is on a marked raw-edge observation model, not on a degree-57 graph or on a literal merger scale.
