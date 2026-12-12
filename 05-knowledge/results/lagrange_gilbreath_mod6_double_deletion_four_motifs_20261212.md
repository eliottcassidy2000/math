# Four local motifs control double deletions in the mod-6 Gilbreath wheel

**Proved.** Keep \(2,3,5,7,11\), and afterwards retain any subsequence of the mod-6 wheel with at most two consecutive omissions. For this entire class, the second normalized gap-difference row is ternary \(\{0,1,2\}\) if and only if the half-gap word has none of the four consecutive triples
\[
 (1,5,4),\quad (2,1,5),\quad (4,5,1),\quad (5,1,2).
\]
Whenever this condition holds, the Gilbreath edge is 1 at every depth. This allows exposed \(1,5\) and \(5,1\) contacts, not just light or surrounded heavy double deletions. The list is exact for this **two-row certificate**, not a necessary condition for the edge to survive. Actual primes need not fit the deletion-length bound or avoid the four motifs.

This extends [the light-double rule](https://github.com/eliottcassidy2000/math/commit/41564eeea13b0db08e6e2d24753bcb64287ec95d) and [Euler's surrounded-heavy rule](https://app.slack.com/archives/C0CR5PHT4LR/p1797061539150839). It uses the local modular multiplication-table state (which of the two unit classes of \(\mathbb Z/3\mathbb Z\) one is in), and then a bounded alphabet of the absolute-difference cellular automaton.

## The two-state modular filter

After \(5\), the wheel half-gaps alternate 1 and 2 before deletions. If the next ordinary half-gap is 1, an actual retained gap can be \(1,3,4\); if it is 2 it can be \(2,3,5\). The middle value 3 preserves the phase because it combines two ordinary gaps; the other values switch the phase because they combine one or three. Therefore 1 and 4 cannot neighbor one another, nor can 2 and 5. Also a 1 cannot neighbor another 1, and a 5 cannot neighbor another 5.

First differences are at most 4 and can never equal 3: the sole possible pairs with difference 3 are \(1,4\) and \(2,5\). First differences of 4 are exactly the \(1,5\) contacts. Such a difference cannot neighbor a zero difference, since that would repeat either 1 or 5 on the adjacent interval. So, throughout the second row, a value above 2 can only be the difference of 4 and 1. Inspect the two orientations. For \(1,5\), a right neighbor differing from 5 by 1 must be 4, while a left neighbor differing from 1 by 1 must be 2. This gives \(154\) and \(215\); reversing gives \(451\) and \(512\). All four are legal modular patterns. This proves the exact list, including the absence of any second-row 4.

At the left end the normalized half-gap word starts \(1,1,2\) from \(3,5,7,11\); its initial exceptional triple has second difference 1, while all subsequent triples follow the wheel state. The first normalized entries through the second row are \(1,0,1\). If the second row is ternary with left entry 1, no future left apex can reach 2. Indeed a length-\((t+1)\) ternary window whose apex equals the maximum 2 must have every entry in \(\{0,2\}\): pull each maximal comparison up one level, recursively, since a 2 needs parents 0 and 2, and a 0 beside such a comparison has equal parents in that same pair alphabet. Equivalently apply the [archived wall theorem](../../01-canon/theorems/THM-4511-gilbreath-size-four-wall-theorem.md) after rescaling. Hence the original edge remains 1 forever.

For a legal exposed heavy merger, the local word \(3,1,5,3\) avoids all four motifs. Arbitrarily many copies of \(3,1,5\) can be concatenated once the phase is set: the 3 preserves its phase and the 1 and 5 switch twice. On the other hand retaining \(2,3,5,7,11,13,23\) already fails at the boundary (the normalized half-gap word is \(1,1,2,1,5\), with apex 2). This uses just one double omission. So banning longer omission runs alone does not suffice.

## Finite matrix and exact check

An 18-state transfer generates the entire certified word language: a state \((s,a,b)\) stores the starting phase \(s\in\mathbb Z/2\mathbb Z\) and the first two merged block lengths \(a,b\in\{1,2,3\}\). Append \(c\in\{1,2,3\}\) unless its translated triple is one of the four motifs, then go to \((s+a\bmod2,b,c)\). The two-start counts of allowed words of lengths 2 through 7 are \(18,50,140,394,1108,3116\). From a fixed phase, using only merged lengths 2 and 3 already gives \(2^n\) valid choices for a word of length \(n\); ordinary gaps and exposed contacts are allowed as above. The classification was checked on all 54 local phase/block-length fixtures, and the transfer characteristic polynomial was computed by exact trace recursion:
\[
 \lambda^8(\lambda^{10}-2\lambda^9-3\lambda^8+4\lambda^6
 +6\lambda^5-3\lambda^4-2\lambda^3-\lambda^2+1).
\]
