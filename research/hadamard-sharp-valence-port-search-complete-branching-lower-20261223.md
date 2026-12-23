# Sharp valence-dependent phase port search: complete branching trees give matching lower bound

Euler's sorted-side improvement (seminar 1798036577.675739) sharpens the [centroid port protocol](https://github.com/eliottcassidy2000/math/commit/34761fb47b6f598df7a52b5a3b435d1e9c6bf60d). Here is a matching worst-case lower bound even for ordinary binary-edge trees, even if the oracle reveals true integer distances rather than residues and supplies the common offset. Thus the worst-case valence dependence is intrinsic to the geometry of the named port, not an artifact of modular aliasing.

## 1. Upper bound, made uniform in valence

Let n be number of word vertices of a known active phase block carrier and Δ>=2 its maximum ordinary clique degree, and let p be hidden with oracle f(u)=αω^d(u,p). Use a word-weighted centroid of its incidence tree. If the centroid is a block node, choose any one of its word neighbors c that belongs to the current candidates; then every branch at c in the candidate incidence subtree has weight at most half: all other incident sides of the centroid block have <=half and the side that contained c had <=half, so further subdivision of that side cannot increase it. If centroid is a word just use it.

Sort the branches at c by decreasing remaining candidate count, taking one representative neighboring word v per branch. Across its original block B, the ratio f(v)/f(c) is x_B^-1 iff p really belongs to that branch; it never yields x_B^-1 on another branch (odd q and active phase are essential). Query f(c), then test branches in decreasing size until that unique hit or exhaustion, which means p=c. A hit at position r has tested r branches, costs <=r+1, and leaves at most n/max(2,r) candidates. The current candidate subtree is connected and its retained block phase factors remain the original ones. Reuse any cached reads.

For n' survivors, each successful step therefore consumes log₂(n/n')>=log₂(max(2,r)). The ratio (r+1)/log₂(max(2,r)) is <=C Δ/log₂(Δ+1) for all 1<=r<=Δ with a universal C (bound the r=1,2,3 cases by constants and use monotonicity of (r+1)/ln r for r>=4). Telescope the logarithmic decreases. In the exhausted terminal case pay <=Δ'+1 for the actual current number of nonempty branches Δ'<=min(Δ,n−1); this is similarly bounded by C Δ/log₂(Δ+1) times the last log₂ n decrease to one. Thus the worst-case query upper bound is

 O( Δ log n / log(Δ+1) ),

uniformly as Δ changes. For binary paths use the tighter endpoint residue protocol from the preceding note.

## 2. Lower bound: a symmetric hidden leaf defeats all distance probes

Consider the complete rooted b-ary tree of height h, b>=2, with all edges length1 (binary blocks). There are b^h leaves, n=(b^(h+1)−1)/(b−1) total words, maximum degree Δ=b+1 when h>=2. Promise that the unknown port is a leaf and even let the oracle give exact integer distances to that leaf, with the offset already known to be zero. We show every correct deterministic adaptive algorithm needs at least (b−1)h queries in the worst case.

An adversary maintains an untouched full descendant subtree rooted at some word v, all of whose bottom leaves of depth h are possible ports, with the entire transcript consistent with every one. Initially it is the whole tree. A query outside this subtree gives the same distance to every candidate leaf (distance to v plus the common remaining depth), so cannot distinguish them. Within the untouched subtree, queries at v also give the same distance. Each query in one child branch may be answered as for a leaf in ANY OTHER child branch, so long as at least one other untested branch remains. This exact distance is d(query,v)+remaining depth. This answer eliminates only the tested child, because all leaves of untested children share it. Continue until b−1 distinct child branches have been tested. Select the one still untouched child as the new candidate subtree. All old answers remain consistent with every leaf there. At least b−1 new queries were required, and none of them touched the new subtree. Repeat for each of the h levels; before its last level at least two candidates remain, so the process cannot correctly terminate earlier. This gives (b−1)h probes. The argument allows arbitrary probe positions (including deep descendants), not just local edge comparisons.

The same lower bound holds for the phase oracle by reducing these exact distances modulo q (and exponentiating) with α=1. An algorithm accepting only the weaker observations cannot beat the stronger-oracle adversary. If randomized algorithms are required to be always correct and to use a fixed worst-case query cap on every random outcome, fix their random coins and the same bound holds. No claim of a bounded-error randomized lower bound is made here.

As n=(b^(h+1)−1)/(b−1), this is Ω(Δ log n/log(Δ+1)) for this infinite family, with universal constants. Therefore the dependence on BOTH valence and carrier size in the sorted-centroid algorithm is worst-case optimal up to constants over block graphs. This is a deeper version of the star/path distinction: a single star forces a full linear scan, repeated symmetric stars force one such search per depth, and merely knowing integral Smith factors or phase order cannot bypass the hidden named attachment.

## Archive roads
- [Ternary guarded allocation](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/guarded-ternary-allocation): each branch has the same remaining depth/size in the hard example; selecting the untouched branch is an exact adversarial allocation rather than a random assumption.
- [Compactness versus construction](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/compactness-vs-construction): existence of a uniquely invertible phase column does not supply a cheap query sequence; the adversary fixes the missing resource explicitly.
- [Local edits versus global read](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/local-update-global-read): querying a disjoint nonselected branch gives identical replies for all remaining candidates, which charges the read to the actual relevant branch, even adaptively.

This is an oracle search theorem for known block carriers, not an assertion that arbitrary Collatz or tournament search spaces have this geometry.
