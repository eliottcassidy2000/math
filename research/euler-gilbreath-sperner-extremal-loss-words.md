# Which marked losses attain the sharp Gilbreath cap coefficient?

The [Sperner cap bound](https://github.com/eliottcassidy2000/math/blob/2ea807ad92387b0bc89624bccbc026c3aae1d915/research/gilbreath-real-cap-sharp-sperner-stability.md) has an exact equality rule at either **outer** base site. This classifies the linear majorant, not equality in every circle triangle inequality of a real cone.

Let n≥3, N=n−1, B=binom(N,floor(N/2)). Follow the larger parent backward and fix the side containing the observed outer endpoint. Write E for expansion on that side and S for a stay. Number steps and sibling losses from zero; loss n is the final marked deficit. A single loss r has coefficient B in the majorant for the endpoint off the mark **if and only if**, for m=floor(N/2) or ceil(N/2), one of the following holds:

* r<n, and the reverse path begins with E^m S^(r−m) E. The last E is the injection of loss r, and the rest of the path is unrestricted.
* r=n, and the full path is E^m S^(n−m).

In particular, on any fixed side and path at most one loss can be extremal for even N, and at most two for odd N. If the sum of the other losses is D and the total deficit is δ, then the endpoint distance to {0,M} is at most Bδ−D. A path without a winning prefix pays at least δ. At depth 1 or 2 the rules for the marked endpoint itself need separate treatment.

## Proof

Use the ordered-label antichain of the cited Sperner proof. The j-th stay before r contributes subsets taking the j-th label (one-based), avoiding all earlier labels, and having size the number of expansions before that stay. If r is an expansion, its family avoids all prior stay labels and has size the number of expansions before r.

A maximum antichain in the Boolean lattice on N points is one full middle layer. For clarity, a random maximal chain gives the LYM inequality and forces a maximum antichain onto the middle rank(s). For two middle ranks, the middle incidence graph is connected and biregular with equal side sizes. A proper nonempty left subset has strictly larger neighbor set: equality in degree counting would segregate a component. Thus no mixed maximum antichain exists. Connectivity follows because any single-element swap in the lower rank can be performed through its union in the upper rank.

Now the full m-layer forces the first nontrivial stay family to take all m-sets whose least selected label is its label. For each stay whose label j≤N−m+1 this family is nonempty in the full layer, hence the number of earlier expansions must be m. This starts at j=1: m≥1, N≥2, and some m-set contains label 1. If no stay precedes r, the only possible winner is the terminal expansion at r=m. If s≤N−m stays precede r, some m-set avoids them all, requiring a terminal expansion after exactly m earlier expansions. If at least N−m+1 stays precede r, the first N−m+1 stays together with the m earlier expansions consume all n steps, so r=n. The converse follows by partitioning the full m-layer by its first selected stay label, with the avoiding family supplied by the terminal expansion when needed. There is at most one candidate r for each m: after the first m expansions, take the first subsequent expansion or the terminal marked deficit. Nonwinning coefficients are integers ≤B−1. At the mark the only coefficient is 1, below B for n≥3.

## Replay and scope

Compared the word criterion with direct suffix-sum propagation for all 458,736 binary reverse words with a marked loss, across depths 3–14. This refines the proof ledger, not the prime-2 wall. The [Newton basis mark](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) is the single-loss chart. The [first-hit boundary](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536) explains why the extremal register is a prefix, not an unordered tally of turns. A finite loss ledger can now reject equality without replaying the internal sign chamber.
