# Cycle session 5/223 — 000161: exact two-observer rank for transitive tournament seams

Start 157, current 161, next 162. [Source](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000161-shallow-functions-sums-of-products): read the mathematical cylinder-product normal form statements, digest (XOR cancellation), and Dedekind–Mertens convolution step of blocks-proof. Standalone combinatorial rank problem only; no applied cryptography or assertion of a new general circuit bound.

Partition the vertices of a tournament into A and B, |A|=a≥b=|B|≥1. One observer sees only the arcs internal to the two shores, the other sees only all cross arcs. Let M be the Boolean communication matrix of global transitivity, with these respective views as rows and columns. Over **every** field,
  rank M = b! Σ_(j=0)^b Eulerian(a,j).
Eulerian(a,j) counts permutations of a symbols with j descents. In particular this is the exact number of XOR-products of the two separate Boolean views over F₂. This strengthens a one-cylinder feasibility test to an exact many-term complexity on a specific shore cut.

## Proof of the Eulerian dimension
Let V_(a,r) be the span of indicator vectors on S_a of ordered partitions into ≤r nonempty blocks, where a permutation belongs iff it lists those blocks consecutively in their stated order, with arbitrary within-block permutations. Every such column has unique lexicographically smallest permutation w, obtained by sorting each block in increasing order. Its descents lie at block separators.

For every w with ≤r−1 descents choose the ordered partition into its maximal increasing runs. Their vectors are independent (distinct minimum support elements). They span: proceed in descending lex order of w, and increasing block count at fixed w. If a separator is not a descent, merge its two blocks. The merged indicator is the sum of all refinements into the original two block sizes. All refinements other than the original have lex minimum strictly greater than w, because the original two blocks are globally increasing across the removed separator. The merged column has the same w and fewer blocks. Rearranging proves the induction. No division is used, so dim V_(a,r)=Σ_(j<r) Eulerian(a,j) in every characteristic.

## Transfer to the shore matrix
Discard zero rows (a nontransitive internal shore never extends to a transitive tournament). The remaining rows are pairs of permutations of the two shores. For any fixed cross orientation that extends to a transitive order, the A vertices fall into ordered equivalence blocks with identical neighborhoods in B; these are consecutive in every extending order. The number of such blocks is at most b+1. Likewise B has ordered blocks. Their order is forced by inclusion of cross neighborhoods; arbitrary internal order within each block on each shore yields a global transitive order, since any one extending interleaving realizes these same blocks. Thus that column is a product of the two ordered-partition indicators, and belongs to V_(a,b+1) ⊗ F^(S_b). Upper bound follows.

Conversely fix a permutation of B. Any ordered partition of A into r blocks, b−1≤r≤b+1, can be interleaved with B so that all b−1 internal B gaps hold nonempty A blocks and any remaining blocks are placed in the two exterior gaps. This makes the B order unique from its cross neighborhoods, and A's possible orders are exactly the specified ordered partition. If r<b−1, refine its blocks into b−1 nonempty blocks (possible since a≥b), then sum over all refinements of fixed block sizes to recover the original indicator. Hence for each named B order, the entire V_(a,b+1) occurs. Sum over distinct B orders gives the lower bound. For b=1 the same argument has no internal-gap requirement.

Exact GF₂ rank replay: enumerate all global permutations n≤8, construct each cross-mask column as bitset of induced internal-order pairs, and eliminate. Counts:
```json
[
 {
  "a": 1,
  "b": 1,
  "rank": 1,
  "columns": 2
 },
 {
  "a": 2,
  "b": 1,
  "rank": 2,
  "columns": 4
 },
 {
  "a": 3,
  "b": 1,
  "rank": 5,
  "columns": 8
 },
 {
  "a": 2,
  "b": 2,
  "rank": 4,
  "columns": 14
 },
 {
  "a": 4,
  "b": 1,
  "rank": 12,
  "columns": 16
 },
 {
  "a": 3,
  "b": 2,
  "rank": 12,
  "columns": 46
 },
 {
  "a": 5,
  "b": 1,
  "rank": 27,
  "columns": 32
 },
 {
  "a": 4,
  "b": 2,
  "rank": 46,
  "columns": 146
 },
 {
  "a": 3,
  "b": 3,
  "rank": 36,
  "columns": 230
 },
 {
  "a": 6,
  "b": 1,
  "rank": 58,
  "columns": 64
 },
 {
  "a": 5,
  "b": 2,
  "rank": 186,
  "columns": 454
 },
 {
  "a": 4,
  "b": 3,
  "rank": 144,
  "columns": 1066
 },
 {
  "a": 7,
  "b": 1,
  "rank": 121,
  "columns": 128
 },
 {
  "a": 6,
  "b": 2,
  "rank": 720,
  "columns": 1394
 },
 {
  "a": 5,
  "b": 3,
  "rank": 714,
  "columns": 4718
 },
 {
  "a": 4,
  "b": 4,
  "rank": 576,
  "columns": 6902
 }
]
```
The eight-vertex ranks at cuts 7|1, 6|2, 5|3, 4|4 are 121,720,714,576. Thus balanced cut is not the hardest even in this simple exact model. For b=1 the general law is 2^a−a. At a=b the total a!b! is attained by identity columns. At fixed b with a large, the Eulerian sum is asymptotic to (b+1)^a by the standard alternating-binomial Eulerian identity, rather than factorial growth.

The previous Riemann observer result addresses whether a *single* product of full-complement arc views suffices; ours addresses two observers, and arbitrary many XOR-products. Weil's matching tensor has rank/rectangle-cover separation: here ordinary field-rank exactly measures XOR decomposition, but it may not price nonnegative covers or deterministic communication. Cauchy's balanced-shore cost discussion motivates checking asymmetric cuts rather than assuming the balanced one is extremal. No general multiparty separation is claimed.

Three source joins:
- [July shear sums count one descent, products count orientations](https://github.com/eliottcassidy2000/math/commit/9d544eb5823da77ebd0d189e7648d06a071ae169). The one-descent count is now one layer of a full Eulerian rank law.
- [March rooted tiling neighborhood profiles](https://github.com/eliottcassidy2000/math/commit/3156c0065c1f858c4b33399f4888b71917547644): hidden named order within one isomorphism class is precisely what the column fiber records.
- [March signed-descent Fourier correction](https://github.com/eliottcassidy2000/math/commit/04fd3a640f2d33167df266d6856caa875916fa45): the ordered partition row elimination uses subtraction rather than counting all refinements as independent. Its integral triangular evidence avoids cancellation assumptions.

The obstruction is an exact transitivity communication matrix rank, not a complete solution of an Erdős problem.
