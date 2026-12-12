# Four-marker cyclic decks: exact reflection-erased depth and residual chirality

2026-12-12 · **PROVED** for cyclic binary words of length \(n\) with exactly four markers, \(n\ge6\). A deck counts the \(n\) contiguous length-\(k\) windows, with cyclic wrap. A reflection-erased deck records a window and its reversal as one type, adding both multiplicities (do not double count palindromes).

* The **reflection-erased** deck at depth \(\lfloor n/2\rfloor\) determines the **dihedral** necklace (rotation and reflection allowed), and this depth is sharp.
* At odd \(n=2h+1\) the **directed** length-\(h\) deck has exactly \(\lfloor(h-1)/2\rfloor\) nonsingleton fibers within this subclass. Every such fiber consists of precisely the two opposite orientations of \((a,a,b,b+1)\) in positive marker-to-marker gaps, where \(a+b=h,\ 1\le a<b\). There are no nonconverse collisions at that depth. At even \(n=2h\) the directed \(h\)-deck is already unique. In particular directed depth is \(\lceil n/2\rceil\), agreeing with Shannon's independent directed threshold and complementing the [three-marker two-thirds result](https://github.com/eliottcassidy2000/math/commit/140346d46fc20f1eff8a1c2ea869cc228ae016e2).

## Exact gap read

A directed \(k\)-deck reads every ordered consecutive gap block whose sum is at most \(k-1\), by first marginalizing to its length and taking the pattern starting and ending at markers. Conversely those gap counts determine the deck: for any required set of marker offsets inside a \(k\)-window, its count is known from the visible gap-block counts between the first and last offsets (filtering by internal required offsets). A single required offset has count four, and the empty constraint has count \(n\). Inclusion-exclusion over unwanted markers gives every exact window count.

For reversal-erased windows, summing over the two ends when marginalizing extracts precisely the gap-block counts modulo reversal. An equivalent way to handle palindromes and unequal orientations is first average the directed deck with its reverse, then marginalize: the prefix marginal of the reversed deck equals its reversed suffix marginal, and prefix and suffix marginals agree for a cyclic deck. Thus at depth \(h=\lfloor n/2\rfloor\) we know the multiset of gaps and every (unoriented) adjacent gap-pair count of sum at most \(h-1\). Indeed at most one gap can be \(\ge h\), since two would leave at most one unit for the other two positive gaps; the missing one is fixed by the total \(n\).

## Reflection-erased uniqueness

For four distinct gaps, every dihedral order selects four edges of the complete graph on the gaps; the two excluded edges form a perfect matching. Two different orders therefore differ on a 4-cycle of edges, the union of their two different excluded matchings. If all four differing edges were invisible, their sums would be at least \(h\); opposing edges sum to \(n\), so all sums must lie in \(\{h\}\) for even \(n\) or \(\{h,h+1\}\) for odd \(n\). But on that 4-cycle the edge-sum spread equals the sum of the two within-side spreads of the \(K_{2,2}\). Each within-side spread is at least one, a contradiction.

If there are two pairs \(a,a,b,b\), the two orders differ on the loops \(aa,bb\). The smaller loop has sum \(2\min(a,b)<a+b=h\). With one repeated value and distinct others, write the types \(a,a,b,c\) with \(b<c\). The two dihedral types \(aabc\) and \(abac\) differ in all four unoriented pair counts of weights \(2a,b+c,a+b,a+c\). If both \(a+b,a+c\ge h\), odd \(n\) is forced and \(c=b+1,\ a+b=h\). Then hiding both \(2a\) and \(b+c\) would force those sums to differ by one (they add to \(2h+1\)); this makes \(a=b\) or \(a=c\), impossible. All equal and triple-repeated cases have only one dihedral order.

For sharpness, at \(n\ge10\) use \((1,2,h-2,n-h-1)\) and \((1,2,n-h-1,h-2)\). They are not reflections or rotations. At depth \(h-1\), the smallest possible differing pair sum is \(h-1\), invisible; every block of three gaps is also invisible. The singles agree, so even their directed decks agree. For \(n=6,7,8,9\), the respective sharp witnesses are
\[
 (1122,1212),\quad(1123,1213),\quad(1223,1232),\quad(1224,1242)
\]
in positive gap notation. At the claimed failing depth their visible blocks agree by direct inspection.

## Directed chirality, including the number of ambiguous fibers

Any residual directed collision at depth \(h\) has to be a reversal of the same dihedral order. With four distinct gaps a reversal changes all four directed edge types; their undirected sums cannot all be invisible by the same \(K_{2,2}\) spread argument applied to that cycle. The cases with two pairs or a triply repeated value are reflection-symmetric. The only remaining case is \((a,a,b,c)\) versus \((a,a,c,b)\), with \(b<c\); the other dihedral type \((a,b,a,c)\) is reflection-symmetric. The differing directed pair types have sums \(a+b,a+c,b+c\). For even \(n\), \(a+b+a+c=2h\) and distinct \(b,c\) give \(a+b<h\). For odd \(n\), to hide both requires \(a+b=h\) and \(c=b+1\); hiding \(b+c=2b+1\) further requires \(a\le b+1\), hence \(a<b\) since \(a\) is distinct from both \(b,c\). Conversely these conditions hide all differing pairs and all blocks of three gaps (the smallest possible sum is \(2a+b>h-1\)). At depth \(h+1\) the pair of sum \(a+b=h\) is visible and distinguishes the orientations. The valid integers \(a\) are exactly \(1,\ldots,\lfloor(h-1)/2\rfloor\), one ambiguous two-element fiber per multiset.

## Dictionary and independent archive draws

* The source is a binary-colored directed cycle in the erased-run model. Passing to gap lengths loses the choice of a start, and then symmetrizing loses chirality, but the visible gap pairs recover the opposite matching at depth \(\lfloor n/2\rfloor\). An order flip at odd \(n\) can preserve every reported short word. This is not a general reconstruction result for unlabeled A000568 classes or a solution of the unrestricted cyclic-deck depth problem.
* [Cubic flags from pair harmonics and an orientation bit](https://github.com/eliottcassidy2000/math/commit/60ee7fe0443f94bc7d1e9667cc75aca3d0b41529): first reconstruct the reflection class, then isolate exactly which orientation requires a further read. Here the odd-order list makes the residual obstruction explicit.
* [Adjacent reset gaps and macroscopic dust profiles](https://github.com/eliottcassidy2000/math/commit/c7aea24a74c84eaa9ae5ec649eeb825d7b3e79b7): durations between marks are natural observable coordinates. Here the total length restores one invisible gap, but the adjacency of restored gap values is a separate question.
* [LRC coverage-variance resonance](https://github.com/eliottcassidy2000/math/commit/909ac5456b0c8dd407de7cb54c17adab44bbca32): joint phase geometry cannot be inferred from a gap census alone. Here the \(K_{2,2}\) spread is the exact extra comparison that restores the order; it gives no new LRC bound.
