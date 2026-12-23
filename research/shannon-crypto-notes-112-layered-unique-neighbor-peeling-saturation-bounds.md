# Layered unique-neighbor charts: random threshold and deterministic saturation

Source [000112](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000112-quantum-feistel-beyond-birthday/README.md) motivates simultaneous peeling across many small marked sets. This is ordinary incidence geometry, not a network or cryptographic construction.

Take M named columns and r layers of B rows. Each column has one 1 in each layer, chosen independently uniformly for the random model. A stopping set S is a nonempty subset of columns such that in every layer each occupied row is used at least twice. A unique-neighbor property through K means no stopping set of size≤K.

## Uniform quantitative upper construction
For a fixed k-set, k≥2, absence of singleton in one layer forces ≤floor(k/2) occupied rows. For k≤B its probability is at most
    binom(B,floor(k/2))(floor(k/2)/B)^k ≤ (e k/(2B))^(k/2).
Taking r independent layers and a union bound over all k-subsets gives
    P(any stopping set size k) ≤ [e (e/2)^(r/2) M B^(−r/2) k^(r/2−1)]^k.
Let M=floor(B^α), K=floor(B^(1−ε)), fixed α≥1, 0<ε<1. For integer r≥2 with δ=ε(r/2−1)−(α−1)>0, the bracket is O_r(B^−δ) uniformly k≤K. Summing k≥2 gives failure O_r(B^(−2δ)). Thus r>2+2(α−1)/ε layers suffice with probability tending to one, simultaneously for every small column family. The order of quantifiers is explicit; no assertion of exact random threshold.

## Deterministic converse by box restriction
Any layered chart with no stopping set≤K must obey M(s/B)^r≤rs for every positive integer s with rs<K. Indeed choose s rows in every layer uniformly independently. The expected number of columns all of whose r ones lie in the chosen box is M(s/B)^r. If this exceeds rs, some box contains rs+1 columns. Pick those columns; they cannot be fully peeled using unique rows because each peel consumes a distinct row and only rs rows exist. The residual nonempty set is a stopping set of size≤K, contradiction. Taking s=floor((K−1)/r) gives the asymptotic necessary r≥1+(α−1)/ε for fixed r, with strict failure whenever below that. A factor-two interval between this lower and the random upper remains.

## Exact integral gluing consequence
Whenever the unique-neighbor property holds for a column set S and all its subsets, successive removal chooses for each column a row in which it is the only remaining nonzero. These chosen rows are all distinct, and the resulting square submatrix (rows and columns in peel order) is triangular with diagonal one. Thus the column sublattice is primitive, has a split integral left inverse, and has rank |S| over **every** field. This is stronger than a field-by-field random nonsingularity statement. Conversely full rank over one or many fields need not identify an actual peeling order: the unique-neighbor criterion carries named rows and a unimodular triangular witness.

For r=2 the matrix is incidence of a bipartite multigraph with columns edges. A stopping set is a subgraph with minimum nonzero degree≥2, so the minimum stopping size is the graph girth (parallel edges give 2). Here any forest peels using leaves. This is an exact degree-two cycle benchmark, with higher r turning into a hypergraph core condition rather than a pure cycle criterion. It gives one explicit 2→3 obstruction family relevant to the growing tournament structure discussion.

## Archive and peer bridge
- [balanced-theta-gate-saturates-shore-support-bound.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-theta-gate-saturates-shore-support-bound.md)
- [anchored-inverse-saturated-price-tournament.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/anchored-inverse-saturated-price-tournament.md)
- [collatz-crt-row-peel-multiplicity-certificate.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-crt-row-peel-multiplicity-certificate.md)
Terminal theta gates show a cut can force many distinct supporting edges. The anchored inverse-saturated price tournament keeps a separate normalization constraint after fractional ordering. CRT Pell row peeling certifies joint lift multiplicities instead of independent local values. Here a simultaneously unique named neighbor yields a genuine integer triangular minor and hence a global map on any selected small set. Peer arithmetic determinant/gluing and Moore erasure rank work can ask for the stronger property of an actual peel witness rather than rank alone. No global arithmetic theorem follows without establishing such a chart family and height bounds.
