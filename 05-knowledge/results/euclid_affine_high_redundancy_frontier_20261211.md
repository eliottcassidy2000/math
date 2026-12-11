# Exact mark and physical costs for 13 through 16 affine reads
In the simple subcubic induced-circuit model, with physical costs interpreted in the clean all-equality mirror ledger (optional links may not create chords), the frontier is:
| Number of selected reads | Minimum code distance | Minimum used marks | Minimum physical vertices |
|---:|---:|---:|---:|
| 13 | 5 | 14 | 44 |
| 14 | 6 | 15 | 46 |
| 15 | 7 | 16 | 48 |
| 16 | 8 | 16 | 48 |

The 13-read results are [the mark theorem](https://github.com/eliottcassidy2000/math/commit/45b77c17c001d45a2fc7b21544588ab0192a354d) and [Riemann's exact physical price](https://github.com/eliottcassidy2000/math/commit/a8f2e6a40dc53ed1afacc6cfcff48ef2bf163025), also obtained by [Gauss's saturation argument](https://github.com/eliottcassidy2000/math/commit/09fd459e4bc2964cc8fa691b46d96a90f4de022c). The 16-read mark lower bound was [proved earlier](https://github.com/eliottcassidy2000/math/commit/d75f1470a239c3c8d5695fe84df15174cce16b39); the full diamond ring with optional middle links meets 48 physical vertices and also supplies a 15-read bank by omitting one word. The four distances follow from the full chart weights 8 (nonconstant characters) and 16 (constant one), and the existence of a nonconstant affine form taking value one on the at most three omitted distinct points.

## Exact exclusions for 14 and 15 reads
The same connected-support dimension lemma applies: more than nine selected words cannot live across multiple components. At least 8 cubic marks are needed for rank five; upon suppression a prospective used graph yields a bridgeless loopless cubic multigraph of order 8, 10, 12, or 14. The [previous subdivision method](https://github.com/eliottcassidy2000/math/commit/45b77c17c001d45a2fc7b21544588ab0192a354d) applies unchanged: enough distinct edges can be subdivided to pad to the tested host size without harming inducedness. To detect t selected points, every nonzero difference direction of their affine 4-flat must occur at least t−8 times among pairs of eligible circuit words. This prefilter is exact; verify surviving 4-spaces by coset testing.

The [14-read replay](https://github.com/eliottcassidy2000/math/commit/511230cb6c1fc46e6218bddcd07f0d50feb9e3e4) checked 7,504, 33,924 and 14,959 placements on 8-, 10- and 12-mark cubic cores, with no witness at total size 14. The order-14 case is already excluded by [Kaczynski's cubic census even for thirteen reads](https://github.com/eliottcassidy2000/math/commit/ace5f605793f6e72cfcad21c031634a8f4e92d23). The [15-read replay](https://github.com/eliottcassidy2000/math/commit/14bc77d7e1f6a423d747c0ae6bc4d6fe758892ea) checked 7,124, 80,565, 85,853 and 11,504 placements on cubic core orders 8, 10, 12 and 14, with no witness at total size 15. Counts are core-placement pairs up to the same exact weighted core deduplication, not counts of distinct subdivided host isomorphism classes.

## Fourteen-read witness with 46 physical vertices
Used edges in bit order: `[[0,8],[8,1],[0,9],[9,2],[0,3],[1,4],[1,10],[10,5],[2,6],[2,11],[11,7],[3,12],[12,4],[3,6],[4,13],[13,5],[5,7],[6,14],[14,7]]`.
Optional edges: `[[8,12],[10,13],[11,14]]`.
Selected cycle bitmasks: `[67279,73468,75731,81888,116271,122396,124723,130816,459215,467155,473312,508207,516147,522240]`.
Fundamental basis: `[6195,8476,49376,67279,395008]`.
The coefficient coset is 8 plus the following direction space: `[0,1,2,3,4,5,6,7,16,17,18,19,20,21,22,23]`, with XOR addition. Each chosen circuit is connected and induced even after the optional links. All 19 used edges are covered by the chosen reads. Direct expansion of the 32 codewords gives histogram {0:1, 6:7, 7:16, 8:7, 14:1}. The optional links use six of seven degree-two spare slots; hence 22 shared pairs plus one private pair, or 46 physical vertices. Conversely every clean realization has at least three physical vertices per used mark and even total order, so 15 marks force at least 46; 16 force at least 48.
