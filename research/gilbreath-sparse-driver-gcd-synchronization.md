# The gcd criterion for synchronizing a sparse fold alphabet

Let \(E\) be a finite selectable alphabet of nonnegative drivers with maximum \(C>0\), and let \(g=\gcd(E)\). A fold acts by \(F_e(h)=|h-e|\). A nonnegative step-two interval \(I=\{a,a+2,\ldots,b\}\), \(a=b\bmod2\), can be collapsed to one height by a word from \(E\) **if and only if** every adjacent midpoint
\[
a+1,\ a+3,\ldots,b-1
\]
is divisible by \(g\). In particular the universal matched-suffix interval \(I_d=\{d\bmod2,d\bmod2+2,\ldots,d\}\), for \(d\ge2\), can reset precisely when \(g=1\), or \(g=2\) and \(d\) is odd. Singletons require no driver; if the alphabet contains only zero, no other interval resets.

This is the sparse-alphabet counterpart of the [bounded all-driver reset law](https://github.com/eliottcassidy2000/math/commit/02a185ea13da9ec76f3b5d90a90f6690acc79f5a). Choice and repetition are allowed. It does not assert that prime-gap differences supply a chosen word.

## A midpoint has only one way to disappear

Follow two original adjacent entries through any word. Until they merge, their distance remains exactly two, since an integer driver either lies outside the open interval between them or is their midpoint. In the latter case their two outputs coincide; in the former their midpoint follows the same fold \(c\mapsto |c-e|\). Therefore it can merge only by its midpoint hitting zero in the scalar fold system. As \(e\equiv0\bmod g\), the midpoint's residue can only change sign, so \(g\mid c\) is necessary.

For sufficiency, every nonnegative midpoint divisible by \(g\) can be sent to zero. Use as many \(C\)'s as needed initially to take it into \([0,C]\). On \([0,C-1]\) the subtraction \(x\mapsto x-e\bmod C\) is implemented by one or two folds, for any \(e<C\) in \(E\): if \(x\ge e\), use \(e\); otherwise use \(e\), then \(C\), obtaining \(C+x-e\). The remaining case \(x=C\) reaches zero in one fold. The directed subtractions generate the subgroup \(g\mathbb Z/C\mathbb Z\), since inverses are positive repetitions in a finite cyclic group. A shortest path within this subgroup uses at most \(C/g-1\) subtractions. Thus a surviving adjacent pair can be merged after \(O(C/g)\) extra folds once the heights are bounded.

For a reset of the whole interval, first apply \(C\) until all heights are at most \(C\); at most \(\lceil b/C\rceil\) applications suffice and subsequent folds preserve this cap. Then process each named adjacent pair of original heights. If it is not already merged, it still has distance two and its midpoint remains divisible by \(g\); use the procedure above. Merged pairs stay merged. At the end the adjacent chain of equalities collapses the whole set. This gives a constructive upper bound \(\lceil b/C\rceil+2(C/g)(|I|-1)\) and avoids assuming that the original interval has all midpoints physically realized by a prime array.

## A two-letter slowdown with an exact shortest pair word

For \(E=\{C-1,C\}\), \(C\ge2\), a midpoint \(1\le c\le C-1\) has exact time to zero
\[
\min\{\,2c,\ 2(C-1-c)+1\,\}.
\]
Before the first zero the orbit stays in \([1,C-1]\). Any shortest word alternates the two involutive reflections, since successive identical reflections would undo one another. Starting with \(C\) gives a decrement by one every two folds and reaches zero in \(2c\) if it never hits zero earlier. Starting with \(C-1\) increments by one every two folds until reaching \(C-1\), and the next \(C-1\) reflection reaches zero; its cost is \(2(C-1-c)+1\). These two alternating candidates exhaust shortest words, so their minimum is exact. A midpoint near \(C/2\) requires order \(C\) folds even though the interval has only two entries, while all drivers up to \(C\) would merge it in one.

An exact BFS over all alphabets with maximum at most seven and all step-two intervals with lower endpoint at most six and upper endpoint at most eighteen checked 7,366 cases. Method analogies: the [prime-collar wheel](a203069-collar-wheel-two-site-coverage.md) separates a permitted subgroup of residues from an actual itinerary, the [tournament reachability refinement](../05-knowledge/results/tournament-refinement-mobius-three-cycle.md) uses a generating local adjacency rather than all pairs, and the [signed Collatz address clock](https://github.com/eliottcassidy2000/math/blob/8c4b1523ce6c72769e1808eaa464c22c04c3dc83/05-knowledge/results/chanpak_collatz_norm_clock_20261115/dyadic_clock.py) motivates retaining the sign when reducing to a modular walk.

## Repeated words have only fixed and 2-cycle midpoint traps

For a nonempty prescribed block with positive maximum \(C\), stop a midpoint at zero at *any* step, not just a block boundary. All surviving midpoints eventually enter \([0,C]\): while above \(C\), a block subtracts its positive total or enters the invariant interval sooner. The block map is 1-Lipschitz, so on any returning orbit it preserves all pairwise distances. An isometry of a finite real set either fixes its endpoints and is the identity, or exchanges them and is a reflection. Thus all periodic survivors lie on a fixed point or 2-cycle whose internal folds avoid zero. After entry into \([0,C]\), tracing \(C+1\) block states is enough to stop at zero or find a repeated state. A periodic word resets an interval exactly if this test reaches zero for each adjacent midpoint.

Coprimality of the alphabet does not guarantee the prescribed word works: for odd \(C\ge3\) the block \((1,C)\) traps \(c=(C+1)/2\) with internal path \(c\mapsto c-1\mapsto c\). The corresponding adjacent pair survives forever, though another word with those same drivers merges it. This says nothing about recurrence of the block in the prime array.
