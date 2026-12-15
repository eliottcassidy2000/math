# Exact fault price of fixed integer interval counts

Fix a finite cap-six wall chart and its parity. The binary decision is required over **all** admitted rows, not only on the genuine prime fixture. A query gives the exact integer sum on one contiguous interval of the chosen bit coordinates. A wrong count is arbitrary, and an erasure is flagged. Fix the coordinate convention before counting: ordinary separator bits and normalized success bits are different observers.

**Theorem.** Suppose the wall has K≥3 essential prefix cuts and can be decided from the interval counts with both endpoints in those cuts. Here a cut is essential when an adjacent swap crossing it (or an exterior bit flip) changes the answer on some input. If D=2e+s+1≥2, then the minimum number of fixed counts tolerating e wrong answers and s known erasures is exactly **ceil(KD/2)**. Repeated reads are allowed, with separately counted faults. For D=2 and for D=3 on the fixtures below the construction does not repeat any query.

## Lower and upper bounds agree

Each essential cut has a passing/failing witness pair related by one adjacent swap. Only counts with that cut as an endpoint can distinguish the pair. At an exterior cut use the one-bit flip instead. Two reply words that differ in fewer than D slots admit a common corrupted report under the prescribed fault budgets: erase as many disagreements as necessary, and split the remaining at most 2e disagreements between the two corruption histories. Therefore every essential cut must appear at least D times among the endpoints. Two endpoints per query give the bound.

For the converse, associate a vertex to each essential cut, with its usual prefix count as a potential. An edge queries the difference of two potentials (orient it from smaller to larger). Any D-edge-connected multigraph on these vertices makes all relative potential vectors recoverable under the error budget: two normalized vectors differ by a nonconstant potential, and its changed-edge subgraph contains the entire cut of a nonempty proper level set. Hence their codewords disagree in at least D slots. This works over integer answers, not just when the replies are binary. It recovers every requested count between the essential cuts and does not recover unnecessary individual heights.

The needed graph has exactly ceil(KD/2) edges. For even D superpose D/2 cycles through the same vertices. For odd D≥3 start with a 3-edge-connected graph with ceil(3K/2) edges and add (D−3)/2 cycles. For even K≥4 use the K-cycle plus its antipodal matching: a cut with only two cycle edges is a proper consecutive arc, which cannot be invariant under the antipodal shift. For odd K≥5 start on K−1 vertices, subdivide an edge and join the new vertex to a third old vertex. A cut that separates old vertices still has at least as many edges as its old cut, because the subdivided edge is replaced by a path. The singleton new vertex has degree three. For K=3 use a triangle with two edges doubled. Every cycle contributes at least two across each nontrivial cut, regardless of repeated edges.

The proof does not infer the clean optimum from the endpoint count. A minimum-edge connected graph uses K−1 queries, but clean decision may need much less because it does not necessarily require recovering the full potential vector. The cycle becomes optimal at distance two specifically because every essential cut needs repeated incidence.

## Two interval conventions on the prime fixtures

The [unnormalized predicate](https://github.com/eliottcassidy2000/math/blob/e435b4dd30815fa54708909d60f67f8b2aa8ef37/research/gilbreath_cap_six_fixed_integer_interval_counts_exact_and_adaptive_search.md) requires an initial forced-zero prefix, one adjacent required-one separator, and hits on the residual inclusion-minimal nonsingleton intervals. The [normalized predicate](https://github.com/eliottcassidy2000/math/blob/07fc972006a104251abe0342a43ee25607e1ea80/research/gilbreath-cap-six-interval-sum-cut-budget.md) complements the forced prefix **before** querying, so the first two obligations become one all-one run. Reorienting those coefficients is legal for the normalized model, not for the unit-weight separator-count observer. Thus the two-million clean optima 21 and 20 do not conflict.

All residual nonsingleton clause endpoints are essential: the minimal clause family of a monotone hit predicate is intrinsic (it is the complement list of maximal failing supports), and swapping across such an endpoint moves that clause to a set with a hole. In the separator convention, the two exterior endpoints of the forced run and its inner transition are essential by swapping across the inner or outer boundary, or flipping at an exterior. In the normalized convention an inner cut within the all-one run is not essential. These same endpoints suffice: read residual clause counts and the required constant-run counts. Repeated endpoints are counted only once.

| Prime prefix | Counted bits | Essential cuts K | Clean optimum or bracket | One erasure | One lie |
|---:|---|---:|---:|---:|---:|
| 2,000,000 | separators | 40 | 21 | **40** | **60** |
| 2,000,000 | normalized success | 39 | 20 | **39** | **59** |
| 8,000,000 | separators | 46 | 23–25 | **46** | **69** |
| 8,000,000 | normalized success | 45 | [24](https://github.com/eliottcassidy2000/math/blob/2d2a541afba5017d20c8f6988d9a79b331213d98/research/gilbreath-eight-million-24-fixed-counts-sharp.md) | **45** | **68** |

Endpoint replay: generate the published minimal inclusive intervals I and the first required singleton index a by the Pascal transform at depths 161 and 171 respectively. The separator set is the union of {0,a,a+1} with the boundary pairs {l,r+1} for the nonsingletons; the normalized set drops a unless it is already a residual boundary. Thus the distinct cut counts are 40→39 and 46→45. The one-lie prices in the odd-order column require the extra edge from the odd graph construction, not a half-integral rounding of a probe bank.

This protects a supplied-cap and supplied-parity decision; it does not independently verify the handoff or prove the infinite wall.

## Extension to 15 million primes

Re-running the Pascal-only endpoint calculation on the later handoffs gives the following exact protected prices. The depth premises come from the [ten-million replay](https://github.com/eliottcassidy2000/math/blob/814c5d167b6321a34fd6b02f8da396f3308fa2c1/research/gilbreath_cap_handoff_composable_boundary_summaries_20261215.md) and [fifteen-million replay](https://github.com/eliottcassidy2000/each-problem/blob/bef19b06b037dcb8557b59915c38b56eb475a64d/gilbreath/packed-wall-fifteen-million-primes-cap-frontier.md). The smaller count at the later frontier is not monotonicity in prefix size: the supplied depth changes.

| Primes | Depth | K separator / normalized | One erasure | One lie |
|---:|---:|---:|---:|---:|
| 10000000 | 171 | 46 / 45 | 46 / 45 | 69 / 68 |
| 12000000 | 230 | 42 / 41 | 42 / 41 | 63 / 62 |
| 15000000 | 230 | 42 / 41 | 42 / 41 | 63 / 62 |

An independent minimum-cut replay checked graph size and edge-connectivity at 469 pairs of K and D (4≤K≤70, 2≤D≤8).
