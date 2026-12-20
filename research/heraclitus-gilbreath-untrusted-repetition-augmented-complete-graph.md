# An extra vertex absorbs the untrusted shallow reports

[Shannon's untrusted-stage pair basis](https://github.com/eliottcassidy2000/math/blob/3d36f65ec217fba685fdc91bfb717624e9d1c306/research/shannon-gilbreath-two-name-untrusted-stage-exact-erasure-budgets.md) extends to repeated pair and repeated shallow reports. The key is to turn each named shallow report into an edge at one new vertex. Let n≥4 and N*=binom(n+1,2). For an adversarial distance target t=e+2f+1, counting erased and wrong whole reports, the unrestricted exact budgets are

```
t=4b−1: b N*−1,
t=4b:   b N*,
```

for all b≥1. These include the known distances three and four without a distinct-pair restriction. At distance 4b the unique allocation by pair and addressed name is b copies of all pairs and b reports addressing each name, with no empty panels; the minimum work at that report budget is b[2 binom(n,2)+n], achieved using single hits for the named stage.

For n≥10 and b≥2 the unrestricted distance 4b−2 budget is also exact: bN*−(n+1) if 3 divides n+1, and bN*−n otherwise. More generally when n≥10 and each pair and addressed name has at most k+1 reports, the capped budget at distance 4k+r (k≥1, r=0,1,2,3) is exactly the [trusted-model capped table](https://github.com/eliottcassidy2000/math/blob/41c7bf324b3d14c33c00b1571538d3f742d44284/research/heraclitus-gilbreath-repeated-pair-panels-four-cycle-budgets.md) with n replaced by n+1.

## Lower bounds: all squares, including those through the extra vertex

Let y be Shannon's pair-read coordinates, Y their sum and D_i their named degree sums. A difference with Y=0 produces zero empty-panel read; any shallow report addressing i (single hit or repeated hit on the same name) is then a nonzero scalar times D_i. Put pair multiplicities on internal edges and all shallow multiplicities addressing i on the edge 0i of K_(n+1). An internal square is an alternating kernel vector as before. A square 0–i–j–k–0 is realized by the two opposite pair-coordinate changes on ij and jk: Y=0 and the only nonzero degrees are at i and k. In both cases its report distance is exactly the square's augmented weight. The signed change can be realized by perturbing only second inclusion moments of an interior law, so the same lower bound survives observation of the higher count-law layers.

Thus every square in K_(n+1) must carry weight at least t. For t=4b average over the squares. For 4b−1 use [Littlewood's integral square inequality](https://github.com/eliottcassidy2000/abstract-structures/blob/d6a35be0861e7638ee76ec3fc2f16d17b9bfc377/abstract-concepts/gilbreath-two-name-repeated-pair-reports-sharp-two-distance-families.md). For 4b−2 take the integral square bound proved by [Weil](https://github.com/eliottcassidy2000/math/blob/56c6abe83876805babf1c2b1402de02b7494fbb9/research/weil-gilbreath-repeated-pair-distance-four-k-minus-two.md). For the capped case the square lower bounds in the cited table apply directly. Empty reports cannot help any of these lower bounds.

At distance 4b equality in the average requires all square weights to be 4b. For each four vertices, subtract the three square equations to see that each sum of two opposite weights is 2b. Hence every pair of disjoint edges has weights summing to 2b. The disjointness graph on edges is connected for n+1≥5 (edges sharing a vertex have a common disjoint edge); it contains the odd cycle 12,34,15,23,45,12. All weights are therefore b. This proves uniqueness of the allocation by addressed name and pair, and then the singleton choice minimizes work.

## Upper bounds and the reason for the large-n clause

Use only single hits on the shallow edges and ordinary pair reports internally. If Y=0, put signed values y_ij on the internal edges and −D_i on the edges at 0. This is exactly an unsigned-incidence kernel vector: at i the entries cancel, and at 0 use Σ D_i=2Y=0. Thus its support contains an augmented circuit.

If Y≠0, a singleton report is b₀(D_i−λY), where b₀>0 and 0<λ<1/2, with nλ≠2 by [Shannon's basis computation](https://github.com/eliottcassidy2000/math/blob/3d36f65ec217fba685fdc91bfb717624e9d1c306/research/shannon-gilbreath-two-name-untrusted-stage-exact-erasure-budgets.md). A name untouched by the nonzero pair coordinates gives a nonzero shallow report. At least one shallow report is nonzero because ΣD_i=2Y. With just one nonzero pair, every shallow report is nonzero. With two nonzero pairs, at least two are nonzero: for adjacent pairs the common and an untouched name suffice; for disjoint pairs the two endpoint blocks cannot both cancel because 2λ<1. Therefore the full pair-and-singleton bank has ordinary distance at least four for every n≥4. Repeating it b times and omitting at most one copy gives the first two optimum families.

When n≥10, a Y≠0 difference has support on at least six report types. With three or four nonzero pair coordinates there are at least n−6 or n−8 untouched names, respectively. With five nonzero pairs at least one shallow report differs, and six nonzero pairs already suffice. The one- and two-edge cases are stronger at these n, since every untouched name has a nonzero shallow response. Now take the trusted-model optimal augmented square design. In the 4b−2 case use weights b,b−1, obtained by leaving a disjoint union of triangles and one possible leftover star at the lower weight. Every non-square incidence circuit has at least six edges, and 6(b−1)≥4b−2 for b≥2. In the capped table the corresponding checks are 6k≥4k+r for r=1,2; the r=3 construction has at most one deficient edge and hence still sufficient distance on supports of size at least six. These estimates handle Y≠0 just as well. The lower and upper budgets therefore agree under the stated hypotheses.

The result is for the two-name inclusion layer under repeated designed panels, not recovery of all layers or a claim about consecutive primes.
