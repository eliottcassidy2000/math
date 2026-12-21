# Uniform difference menus: exact reflection classes and a three-letter rigidity cutoff

Combine [Shannon's semantic conflict graph quotient](https://github.com/eliottcassidy2000/math/blob/bc1b31812d0eb4918cd85ba0a552a70a8e12c914/research/shannon-gilbreath-conflict-graph-exact-semantic-cut-quotient.md), [Euler's one-hole hidden split](https://github.com/eliottcassidy2000/math/blob/d8c36303b9bad3f47429c15bc22467775de92985/research/gilbreath-single-hole-menu-hidden-split.md), and the [exact two-boundary observer](https://github.com/eliottcassidy2000/math/blob/f4274594106a7bd766eb93ea14a3286310af884a/research/gilbreath-single-vertex-language-cut-exact-dynamic-factorization.md). This obtains an all-size classification of merging the native middle-value states when both shores contain at least three output differences. It applies to a uniform finite menu S of allowed raw values, not arbitrary prime-wheel menus.

Let S be a nonempty finite subset of integers, min m, max M, diameter D=M−m; let rho(s)=m+M−s. For a word of raw labels from S, adjacent absolute differences are the output. Place a cut at a shared raw vertex with value s. For a fixed left output word u and right output word v, compatibility is exactly whether the possible terminal raw values of u intersect the possible initial raw values of v in S. The conflict graph on native states joins s,t if some incompatible (u,v) reaches s from the left and t from the right. Merging any independent class is exact; the minimum quotient width by merging existing states is its chromatic number.

## 1. No full split after three outputs, unless the menu is binary

For |S|>=3 choose an interior raw value x and set d=x−m, with 0<d<D. Output pair (D,d) is attainable by (M,m,x), and (d,D) by the reversed word. But the triple (D,d,D) is impossible: both diameter differences force their incident raw entries to be endpoints m or M, so the intervening difference is either0 orD. Therefore for any split into two nonempty output words of total length at least three, one side can carry (D,d), the other D (or the reverse). Pad the chosen words with zero differences to their required lengths; each is separately allowed, but their concatenation contains the forbidden triple. Hence the language is never Cartesian across such a cut.

For |S|=2, any word over {0,D} is allowed by retaining or toggling its raw endpoint; for |S|=1 the language is trivial. These are exactly the fully independent menus for all output lengths. Two-output hidden independence is a genuine short-window exception, not a property which extends to all overlaps.

## 2. Two output differences already force reflection classes

For any s∈S, the two-letter prefix (D,s−m), starting from free raw values, has terminal raw set exactly
  O_s = {s,rho(s)} ∩ S.
In fact the diameter forces the first two entries to be endpoints, and the second distance then has precisely these two possibilities. Reversing yields a suffix word with exactly the same initial raw set. For any prefix/suffix lengths a,b>=2, pad with zero outputs on the free outer sides; the possible seam sets remain exactly O_s.

Distinct reflection orbits are disjoint. Thus the cut conflict graph contains every edge between distinct reflection orbits. At least one state per reflection orbit is necessary. If S is centrally symmetric (rho(S)=S), the global reflection of every raw path preserves all absolute differences, so reflected raw states have exactly the same incoming and outgoing word languages of every length. Merging each reflection pair is therefore exact. We conclude:

**For every centrally symmetric finite S and every seam with at least two output differences on each shore, the exact minimum width among merging native raw states is ceil(|S|/2).** The conflict graph is the complete multipartite graph whose parts are reflected pairs and an optional fixed midpoint. The reflected pair is a literal counterpart of pairwise converse; the midpoint is self-converse. This does not use a numerical coincidence of state counts.

## 3. Three output differences remove every nontrivial reflected merge if S is asymmetric

If S is not centrally symmetric, choose t∈S with rho(t)∉S. Necessarily t is not the midpoint. The first two output differences (D,t−m) now force the raw terminal value t **uniquely**. For a retained reflection pair s!=rho(s) with both present in S, the next distances to t are different:
  |s−t| != |rho(s)−t|,
because the unique point equidistant from s and its reflection is the midpoint.

Use the three-letter prefix (D,t−m,|s−t|) and the reversed suffix of (D,t−m,|rho(s)−t|). The possible seam values are exactly those entries of S at the respective specified distances from the uniquely forced t. They are disjoint because the distances differ. Thus s and rho(s) conflict even though they belong to the same reflection orbit. Prefix/suffix outer zeros extend this to any lengths a,b>=3.

Together with the inter-orbit edges of §2 this proves:

**For every noncentrally-symmetric finite S and every seam with at least three output differences on each shore, the native-state conflict graph is complete and no two distinct raw states can be merged without introducing an impossible word.** The exact minimum width is |S|. This includes the asymmetric one-hole menus which give a fully independent two-output language. It is a sharp structural distinction between short-window ambiguity and long-shore relational rigidity. The conclusion concerns merging native middle-value states, not arbitrary recoding or an NFA with fresh states.

### Why this is useful

There is no need to enumerate all words to decide the long uniform-menu case: inspect only the reflection closure of S. Diameter probes create orbit selectors, and a single unpaired raw value serves as a third-letter distinguisher. In the centrally symmetric regime the quotient is forced by reflection; in the asymmetric regime the extra mark breaks every remaining pair symmetry. This turns the old two-vs-three output examples into an all-size exact structural theorem. For actual wheel menus the available raw states and residual edge languages are not uniform; the theorem does not force that general case to be complete, and one must still use the exact semantic compatibility tests there.

The result is also a caution for proof compaction: the prefix and suffix of a known short exact split cannot simply be declared independent after expanding the collar. This is the same general issue as preserving a common marked integral lift under gluing, rather than recovering only its two marginals.

## 4. Arbitrary recoding cannot beat the three-letter width: Boolean rank via two reflections

Euler's [Boolean rank versus old-state coloring](https://github.com/eliottcassidy2000/math/blob/a6e0b7955b168da9dfdb567e8a985c0913137491/research/gilbreath-cut-boolean-rank-nine-vs-eleven.md) shows that a general language may admit a cheaper entirely new seam. For these uniform menus the long-shore rigidity is stronger: it determines the Boolean rectangle-cover rank of the entire compatibility matrix, not just the minimum obtained by merging native state values.

For symmetric S with a,b>=2, choose one representative of each reflection orbit and use its orbit-selector word on both shores. These yield an identity submatrix indexed by the orbits, so the Boolean rank is at least ceil(|S|/2), matching the reflection quotient.

For asymmetric S, keep the uniquely selectable t from §3 and introduce the second reflection tau(s)=2t−s, with a different center. Let V_s={s,tau(s)} intersected with S be the terminal set selected by the three-letter word (D,t−m,|s−t|). Both O_s (padded with an outer zero to length three) and V_s are available as prefix selectors and, by reversal, suffix selectors at every shore length at least three.

On S form the graph with nonloop edges joining reflected pairs under rho or tau when both endpoints are present. It is the union of two matchings and is a disjoint union of paths: a cycle would necessarily alternate the two reflections, whose composition is translation by the nonzero integer 2t−m−M, impossible on a cycle. Color each path alternately with two colors. At a state s of color zero choose the accepted prefix/suffix pair (O_s,V_s), and at color one choose (V_s,O_s). Each pair is accepted because both sets contain s. These |S| pairs constitute a fooling set:
- If two states are adjacent by rho, their opposite colors give one cross intersection involving the two distinct tau-orbits, which are disjoint. The tau-edge case is dual.
- If two states are distance two in their path, they have the same color. A cross intersection can only come from the middle of a two-edge path with the required rho/tau order. Both cross intersections would require a second path of opposite edge order, giving a cycle. Hence at least one cross pair is absent.
- If their distance is at least three or they are in different components, their one-step neighborhoods do not even intersect.

No all-one rectangle can therefore contain two of these |S| accepted pairs. The native |S| middle values already give a cover by |S| rectangles. Hence the exact Boolean rank for an asymmetric uniform menu, at any seam with at least three output differences on both shores, is **|S|**, even if arbitrary fresh seam states may replace the old ones. The centrally symmetric rank is **ceil(|S|/2)** at every seam with both shores of length at least two. This is a genuine special geometry where a full replacement cannot beat merging, unlike the 14-state actual wheel example. The proof uses two reflection involutions, one global and one pinned by a non-self-converse marked value; their nonzero translation makes the rigidity an alternating-path theorem rather than a finite case census.
