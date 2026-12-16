# Contiguous intervals erase the two-hot sparsity saving

In the [all-depth two-hot test](https://github.com/eliottcassidy2000/math/blob/c95a993bdb7344205502fd4f500697c788f05462/research/gilbreath-two-hot-all-depth-physical-parity-sharp-adaptive-budget.md), let a binary tape of n sites have at most two hot sites. Decide zero vs nonzero with one wrong independently reported XOR, but each queried support must be a contiguous interval and no interval can be repeated. For n≥3 the exact minimum is
```
fixed     ceil(3(n+1)/2)
adaptive  n+3.
```
These are also the exact costs with *no* sparsity promise. This is the all-depth condition, not the terminal-wall function and not a claim that arbitrary interval checks are named cells in the difference triangle.

Use the n+1 prefix labels p₀=0,p₁,…,p_n. A query interval is a single edge between two prefix vertices. Even with the two-hot promise the rival set includes the cut of every singleton prefix vertex: an interior toggle uses two adjacent hot sites, while toggling either endpoint uses one (for vertex zero, complement the cut labels to fix p₀=0).

## Fixed

Every vertex needs degree at least three or its allowed singleton cut lies within distance two of the zero report word. So at least ceil(3(n+1)/2) edges are necessary. For an even number N of prefix vertices, take a cycle plus the antipodal perfect matching. Every cut with only two cycle crossings has a smaller shore consisting of a cyclic interval with at most N/2 vertices; its antipodal edges cross, so all cuts have size at least three. For odd N≥5 use the even construction on N−1 vertices, subdivide one edge and join the new vertex to any third vertex. A cut separating old vertices has at least the original crossing count, because the subdivided path contributes at least the original edge. The singleton new vertex has degree three. Counts match the lower bound in both parities, so the fixed bank even protects arbitrary cuts.

## Adaptive: a last edge creates a two-rival trap

Suppose at most n+2 reports suffice. On the all-zero path, before its last available report all singleton rivals must already differ at least twice. Otherwise an allowed singleton uses at most one lie to mimic the prefix, and honest zero can still use its lie to copy the singleton’s final report. Therefore the prefix at that point has minimum degree two. With at most n+1 edges on n+1 vertices, it has exactly n+1 edges and every vertex has degree two. It need not be connected.

Change the reply on its last edge uv from zero to one. Now zero, the u-singleton, and the v-singleton all remain possible: zero spent its lie on uv, and each singleton spent its lie on its other incident edge of the opening graph. The only comparison positive on both singleton rivals is uv itself. That interval cannot be repeated, so a single remaining report cannot resolve this branch. Thus at least n+3 are necessary.

For the upper bound, read the natural prefix cycle (n singleton tape reads and the whole interval). Any truthful cycle word has even parity; any nonzero tape has at least two cycle transitions. Therefore a transcript with zero positives certifies zero, and one with at least two rules out zero. If edge e is the only positive, the lie is already spent and the only candidates are zero and true cycle words with positives {e,f}. Take the two fresh chords whose paths have length two and consist of e plus its preceding or following cycle edge. The paths overlap exactly in e. At least one chord returns one on every {e,f} and both return zero on zero. This uses at most n+3 reads, works for every tape, and never rereads an interval.

For n≤2 the whole interval menu is a graph on at most three vertices, so a singleton and zero have distance ≤2 even with every query (adaptive interrogation cannot distinguish inputs with an overlapping full report vector).

## Connection

The [physical shared-edge floor](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cut-codes/one-lie-shared-edge-vertex-budget-and-hamilton-cycle-criterion.md) uses a connectivity condition with arbitrary cuts. Here connectivity of the opening is not necessary for the lower bound. The small promised rival set already contains both endpoint singletons of the last edge. This is why an interval menu loses the logarithmic pooled advantage: putting addresses on a line does not make interval queries arbitrary address-bit cuts.
