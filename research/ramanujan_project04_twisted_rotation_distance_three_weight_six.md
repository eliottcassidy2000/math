# The twisted distance-three rotation bank has weighted margin six

For odd g and an odd rotation subgroup of order L≥3, use the [twisted quotient matching bank](https://github.com/eliottcassidy2000/math/commit/f0ae49d0a301af93002171274b226aa7cd8ff1b4). Let n=g/L, put a singleton at the last name of each block, and choose a perfect matching of the other n−1 residue names on the quotient. In each pair a<b, always connect the smaller residue in block j to the larger residue in block j+1. This specific twist retains the optimal rank and address count.

For g≥5 the minimum total weight of a signed comparison **among comparisons with a weight-two report** is exactly **six**. It stays six after splitting any selected matched edge orbit into its endpoint singleton orbits. This is sharper than the five units [needed for the full-radius L1 decoder](https://github.com/eliottcassidy2000/math/commit/0a34c5db11e0943139ad020e824fe69e2758ace5). For g=3 the analogous sharp value is five.

Here a signed comparison is a nonzero vector in {-1,0,1}^g. The weights are |x_i| at a singleton and |x_i+x_j| at a pair. A unit report is a crossing edge or a marked nonzero name; a weight-two report comes from a same-sign pair.

## Proper support

If the support has at least two cycle components, at least four cycle edges cross. Otherwise it is an interval with two cycle crossings. With at least two singleton names active the desired four unit reports are already present. With no singleton the interval sits inside one block, so every matching chord from it leaves. If the interval has only one active name there is no doubled report, and otherwise there are at least two matched names to supply the extra units.

It remains that precisely one singleton is active and the interval contains another name. If it extends left of that singleton, it includes the largest matched residue of the left block. That residue is the *larger* endpoint of its quotient pair, and its mate is in the preceding block, outside the interval. If the interval instead extends right it includes the smallest matched residue in the right block, paired to the following block, again outside. Since L≥3 and there is no second active singleton, these are genuinely outside blocks. Thus all proper supports with a doubled report have at least four unit reports and total weight at least six.

## Full support

When L≥5 the singleton orbits pay five units, and one doubled report suffices. When L=3 and n≥3, the only case to rule out has exactly one same-sign cycle edge and no doubled matching report. On one matching orbit, the forward arc length δ=n+(b−a) satisfies n<δ<2n and the three arcs begin n sites apart. If δ is odd, some such arc contains the unique same-sign cycle edge (the arcs cover the circle); its endpoints are then the same sign. If δ is even, some such arc misses that edge (three arcs of this length cannot share a common edge); its endpoints are again the same sign. Either way the full signed board has a second doubled report. At g=3 there are only three units and an odd cycle can contribute just one doubled report, explaining the exception.

Finally two adjacent names of equal sign give total weight exactly six, because each name has three incidences and signs are nonnegative. The pair between them is doubled. Splitting any matched pair into its two singleton endpoints cannot decrease total weight, and preserves those three incidences; the same adjacent witness remains doubled on the original backbone. This proves sharpness throughout the minimum-rank part of the frontier. Adding further distinct pairs only increases the lower bound.

This is a numerical sensitivity statement for an observer of finite depth histograms, not a global arithmetic descent claim.
