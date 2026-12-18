# Half-full XOR lifts have arbitrarily large minimal obstructions

The [three-even-seam theorem](https://github.com/eliottcassidy2000/math/blob/b9b508de5041e20538aa1612d579cbe8c1b7d539/research/gilbreath-three-even-xor-seams-complete-tetrahedral-classification.md) classifies four half-full blocks by a tetrahedral profile. There is no fixed-size local test for arbitrary numbers of cumulative masks, even when every mask differs from zero in just two positions and the width is dyadic.

Let the width be 2h, h≥2. A common half-full lift of a collection of masks M is a word x of weight h such that every x xor M also has weight h. On the named sites choose a center c and h+1 distinct leaves. Take the mask family consisting of zero and the h+1 masks {c,l}, one per leaf. It is a **minimal infeasible family of h+2 masks**:

* Keeping zero forces wt(x)=h. Flipping {c,l} then preserves weight exactly when x_c differs from x_l. The common lift would force a color class of at least h+1 leaves in a balanced 2h-site word, which is impossible.
* Remove any one leaf mask. Set x_c=0, the other h leaves to 1, and all remaining sites to 0. Every retained mask now passes.
* Remove the zero mask. Set the center and every leaf to 1, all other sites to 0. Its weight is h+2, and every retained mask lowers it by two.

Thus every proper subcollection passes. In particular at width 8 there are six cumulative masks with no common balanced lift, even though every five have one. All masks are even, so ordering them and taking consecutive XOR differences gives legitimate even seams. Checking subcollections here means checking the same named cumulative blocks, not removing seam instructions and recomputing the cumulative addresses.

## Exact graph dictionary in the weight-two sector

With zero retained, an arbitrary family of weight-two masks is a graph whose edges demand opposite colors. Feasibility is equivalent to bipartiteness plus a size test. For each connected component, including isolated vertices, write its two bipartition sizes as a_i,b_i. Components may be colored independently with either sign; hence the exact number of balanced lifts is
```
[z^h] product_i (z^(a_i)+z^(b_i)).
```
This provides a simple proof that local parity checks and global capacity are different obstructions: the star has no cycles at all, but the two shores cannot both be made half-full. The coefficient test carries the named sites as capacities, much as the [fixed integral group lift](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4c2bf57495d69061047fa050a1cdf3440cee4285/sources/balanced-cut-group-fixed-lift-obstruction.md) carries orbit sizes rather than only local fixedness. This result is about arbitrary parity masks in the finite model. It does not assert anything about actual prime gaps or disprove Gilbreath's conjecture.
