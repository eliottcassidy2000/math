# Noisy metric reads on every higher hidden-coordinate slab

Continue [the six-coordinate one-lie edge budgets](https://github.com/eliottcassidy2000/math/blob/d31a7ffde009ab8d22c1f99e822f5c9228f28ef8/research/littlewood-petersen-slab-hidden-coordinate-one-lie.md) and [the higher-slab triangle-bias theorem](https://github.com/eliottcassidy2000/math/blob/de31df06ae58227a48ac70156fa6807b9976adef/research/lagrange-hypersimplex-triangle-bias-reconstructs-folded-distance.md). A coordinate atlas is supplied but the hidden coordinate is not named. Triangle signs are not the queries here. We read **physical edges** of the middle hypersimplex prior to forgetting which coordinate was hidden, through their short/long class in the projected slab.

**Theorem.** For n=2m≥6 coordinate names, fixed local edge reads recovering the hidden name despite one wrong read cost exactly ceil((6n−1)/5). At n≥8 this same fixed budget also recovers an unknown global calibration reversal of short/long answers. The six-coordinate exception is 7 unsigned and 9 with calibration, as in the earlier result. A calibration reversal of the query instrument is not an automorphism of the intrinsic triangle register.

## Why the same pair queries survive the exceptional cutoff

A hypersimplex edge exchanges i,j, so its squared Euclidean length before hiding a coordinate is 2. Deleting the hidden coordinate drops that to 1 exactly when the coordinate is i or j. Thus every local read is an incidence bit of a two-name subset, regardless of dimension or sign-reversal symmetry of the intrinsic two-graph. Every unordered pair of names is physically available: hold the other m−1 occupied coordinates fixed and exchange the two names. We use only one physical copy of each pair in our upper bank.

## Lower bound for any selection of physical copies

Write B for the query budget. The bank is a multigraph on n names; a name has the incidence word of its incident queries. Two names i,j have distance d_i+d_j−2m_ij. To withstand one lie, all distances must be at least three. A degree-zero name forces every other degree to be at least three, yielding the claimed bound for n≥5.

If all degrees are at least two, let a be the number of degree-two vertices. Those vertices cannot be adjacent to each other. Their 2a stubs go to higher-degree vertices, so the total degree satisfies both 2B≥4a and 2B≥3n−a. Hence 2B≥12n/5.

The only remaining possibility is one degree-one vertex. Its neighbor has degree at least four. All a degree-two vertices attach their 2a stubs to the higher-degree set (the low vertex's only edge is already used on its high neighbor). Thus 2B≥2+4a. Counting minimum degrees in the higher set and the mandatory extra degree of the leaf's neighbor also gives 2B≥3n−1−a. Weight the second bound four times and add the first: 10B≥12n−2. This proves the lower bound even for repeat logical questions on different physical edges.

## Exact banks, with sign calibration free above six

Use disjoint n=5 blocks K_(2,3) (6 edges), together with one of the graphs below on 5+(n mod 5) names. The n=6 bank is K_(2,3) with a leaf attached on the degree-three side. All graphs are written as zero-based edge names.
```
5: 02 03 04 12 13 14
6: 02 03 04 12 13 14 05
7: 03 13 04 14 05 25 16 26 02
8: 03 13 04 14 05 25 06 26 17 27
9: 04 14 15 25 26 36 37 07 08 28 13
```
The counts 6,7,9,10,11 are exactly ceil((6n−1)/5) for the five base sizes. Adjacent vertices never both have degree two, and the only leaf has a degree-four neighbor. Hence distances are all at least three, also across disjoint blocks.

With unknown sign, the message set contains each word and its complement. Cross-sign distance equals B minus the unsigned distance. At n=8 the maximum unsigned distance is seven and B=10. At n≥9 the maximum is at most eight, since the maximum degree is four, and B≥11. Hence every cross-sign distance is at least three too. This proves the exact same optimum for unsigned and signed calibration at every higher slab dimension. All 166,640 pair distances for the prescribed constructions from n=5 through n=100 were independently checked.

The six-coordinate geometry remains exceptional for intrinsic global triangle reversal. The *query* distinction here is different: even where no intrinsic reversal exists, one might not know which sign the measuring device calls short. This can be recovered without an additional fixed read above six. The linear budget relies on local edges. If arbitrary marked pair distances may be read instead, their deleted-distance deficit queries an arbitrary even-sized symmetric difference of two m-sets; for n=2^k≥8 the k balanced binary-address subsets already give optimal noiseless logarithmic cost. This does not make a local edge into a long-distance read.
