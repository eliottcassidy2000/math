# The sharp Dedekind gap between merging cut states and replacing them

[Shannon's conflict graph](https://github.com/eliottcassidy2000/math/blob/bc1b31812d0eb4918cd85ba0a552a70a8e12c914/research/shannon-gilbreath-conflict-graph-exact-semantic-cut-quotient.md) prices merging old states. A different operation is to replace the cut by any exact family of new states. If the latter needs exactly k states, the worst possible minimum width under merging alone is **D_k−2**, where D_k is the kth Dedekind number (the number of up-sets of the Boolean k-cube). This sharp bound is a formal language-cut theorem; it is not a bound on the actual 2,803 or 2,909 wheel fixtures.

## Upper bound

At a fixed cut, a state contributes a rectangle of compatible prefix and suffix words. The minimum number of fresh states is the minimum cover by all-ones rectangles, i.e. [Boolean rank](https://www.sciencedirect.com/science/article/abs/pii/S0166218X22001172). Fix a k-rectangle cover. Encode a prefix u by its cover mask X(u)⊆[k] and a suffix v by its mask Y(v). The pair is legal exactly when X(u) and Y(v) intersect.

Consider a nonempty inclusion-maximal all-ones rectangle A×B. Take the upward closure U of the masks X(u) for u∈A in the full Boolean cube. U is nonempty and cannot contain the empty mask. The set B is exactly the observed suffixes whose masks meet every member of U: upward closure does not change the hitting condition, and maximality requires all such suffixes. Once B is known, A too is fixed by maximality. Thus different maximal rectangles give different U, with at most D_k−2 choices (exclude the empty and full up-sets).

Assign each old cut vertex to any maximal rectangle containing its contributed rectangle. Group vertices with the same assigned rectangle. Every new cross-splice within a group is still in its assigned rectangle, so this merging adds no word and removes none. The claimed bound follows even though the old graph might have many more states and a joining heuristic might do worse.

## Tightness

Use all nonempty subsets of [k] as both word alphabets (words can have length one on each side), with acceptance exactly when the two subsets intersect. The k coordinate rectangles give an exact fresh realization. The singleton words on each side form a k×k identity submatrix, proving that k fresh states are necessary.

For each nonempty up-set U not containing the empty mask, let
```
B(U) = { Y : Y meets every X in U }.
```
It contains [k]. The left set compatible with every Y in B(U) is exactly U. Indeed, for any X outside U, its complement belongs to B(U), since no member of U can be a subset of X. This complement witnesses incompatibility. Thus U×B(U) is a distinct maximal rectangle for each of the D_k−2 choices. Build the old cut with **one state per such rectangle**. This does represent the entire relation: every intersecting pair belongs to some coordinate rectangle and hence a maximal rectangle. No two old states can merge: their joined rectangle would properly contain two distinct maximal rectangles. The conflict graph is complete, so its chromatic number is D_k−2.

For k=1,2,3,4 this yields widths 1,4,18,166; enumerate masks of lower sets of choices to replay these finite values, or use [the standard Dedekind sequence](https://oeis.org/A000372). Arbitrary subfamilies of the middle layer yield at least 2^binom(k,floor(k/2)) different up-sets, explaining why the separation is much larger than a simple polynomial. Yet for this tight example deletion of old states alone can keep the k coordinate rectangles (these are maximal here), a third operation with a different price.

## Connections and scope

* [Fermat’s retained-port theorem](https://github.com/eliottcassidy2000/math/blob/753294bb30f9403920e07bcf200b3750b28df3c2/research/fermat-gilbreath-minimum-live-port-basis-at-language-cuts.md) chooses a hitting set of old ports. In the tight family it gets k while every merge-only strategy needs D_k−2; deletion and merging really are incomparable operations on an indicated bank.
* [The Ferrers/Boolean divisor-shore transform](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-floor-carry-to-tagged-divisor-shores.md) retains inclusion labels. Here a maximal rectangle is remembered by a whole up-set, not by an additive rank or a single upper site.
* [Euclid's copied dyadic seam](https://github.com/eliottcassidy2000/math/blob/dc3e849d94cb8972e0067191180ccd946aef8d82/research/euclid-gilbreath-dyadic-copy-seam-width-with-fixed-wheel-marks.md) uses a large identity to force genuine fresh-state width. The tight example here only has the k-dimensional singleton identity; its much larger conflict clique is an artifact of requiring old-state merges. This is why neither a large clique of old states nor a large structural width by itself proves a large fresh-state lower bound on the wheel.
