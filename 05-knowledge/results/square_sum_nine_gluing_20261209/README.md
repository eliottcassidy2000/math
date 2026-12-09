# Scale-nine square-sum gluing: a bounded return after every first residue

2026-12-09. **PROVED by finite certificates:** a one-step paired transition at every scale-nine residue from a concrete marked profile, and a complete bounded-return code: choose any first residue and return to the profile within at most three lifts. **OPEN:** a closed rule allowing an arbitrary choice at every individual lift. This is stronger than separate single-path glues and weaker than a full ternary induction. It does not re-prove the ordinary unmarked eventual theorem.

## Inheritance and repair

The [previous nine-block session](../chanpak_ternary_return_and_square_sum_nine_block_20261209.md) stranded 86 with the old endpoints 8/10 and prefix-only cuts. Its extra cuts 2–7 and 4–12 create new small ports but do not automatically preserve positional parity. The [certified scale-49 assembly](../seeded_eventual_cycle_theorem_20261019/SEEDED_INTERVAL_THEOREM.md) supplies the nice-pair principle: common labels must have the same parity of position, not merely cover their sets independently. The [marked 23/25 relay](../simplex_tournament_mod18_20261205/THREE-PLUS-ONE-PORTS.md) motivates remembering which state returns. The old “close scale nine” search hit is an LRC calculation, not this construction.

The successful input profile **F** for paths of lengths \(n,n+1\) requires:
- Both paths start \(1,3\).
- Both have the directed edge \(12\to4\) before \(2\to7\); the positions of 12 and 2 are **even** (positions are one-based).
- The even-length path ends at 5, the odd-length one at 13.
- Every common label has equal position parity in the two paths.

The certificate has actual input pairs at \(n=54,62,70,72,78\). These prove the profile is inhabited. The new cuts use the directions and polarities appropriate to F, not the previously conjectured \(4\to12\) chart.

## Universal finite calculation

Take \(4\le d\le12\), \(p=n\bmod2\). In the offset \(c\in[-4,4]\), use the long member exactly when \(9+(-1)^{n+1}c\le d\). Lift position \(j\) to \(9x_j+(-1)^j c\). The 9 lifts cover \([5,9n+d]\) exactly; each common source label fills a full block of 9 consecutive values across the offsets, and the long-only label fills the first \(d-4\) slots of the next block. Add the independent singleton labels \(1,2,3,4\). Cut the three marked edges \(1\!-\!3,12\!-\!4,2\!-\!7\) in every lifted path and treat the four pieces as reversible atoms. Their endpoints and length parities depend only on the profile, offset, and chosen short/long parity.

A verified port word traverses each atom once, uses square connectors, and returns the indicated output marks with their parity. Crucially, in each output all four atoms of the **same offset** have the same parity shift between absolute output position and original input position. Each shift agrees between the two outputs, as do positions of the four singleton connectors. This stronger check allows a common source vertex to move between pieces in the input nice pair. Merely matching the head parity or matching phases of corresponding pieces without testing that migration is not sufficient.

Here are the output profiles for **even input \(n\)** (q=0 is even, q=1 odd, at the first vertex of the specified edge):

| \(d\) | marks in path order \((a,b,q)\) | endpoints (even, odd) | returns F |
|---:|---|---|---|
| 4 | \((7,2,1),(4,12,1)\) | \((8,5)\) | no |
| 5 | \((7,2,1),(4,12,1)\) | \((6,5)\) | no |
| 6 | \((12,4,0),(2,7,0)\) | \((5,9)\) | no |
| 7 | \((4,12,1),(2,7,0)\) | \((5,9)\) | no |
| 8,9,10,12 | \((12,4,0),(2,7,0)\) | \((5,13)\) | yes |
| 11 | \((2,7,0),(4,12,1)\) | \((5,6)\) | no |

For **odd** input parity use the even table at residue \(16-d\), swapping its two words. Indeed changing \(p\) and complementing the short/long index preserves every block length parity; the inequality selecting the long member exchanges the two words under this residue involution. The symbolic verifier checks both sides explicitly.

Run:

    python3 verify.py

The certificate is independent of the search implementation. All 40 symbolic rows are checked, with one-step expansions on the five input fixtures and on the actual odd-input \(495/496\) pair returned from \(54/55\). The checker makes each square join, shared parity and even/odd endpoint assertion explicitly. It does not claim the output profiles form a closed table.

## A literal infinite partial recursion

The four F-to-F residues for even input are \(8,9,10,12\). Their odd-input partners are \(8,7,6,4\). At each construction level any pair in F again has exactly four certified F-children with distinct indices. Different parents have disjoint child intervals \([9n+4,9n+12]\), so from the seed \(54/55\) this gives **exactly \(4^k\) marked pair indices in the certified depth-\(k\) tree**. Among them \((4^k+2^k)/2\) are even and \((4^k-2^k)/2\) odd, by the 3-stay/1-flip parity matrix. This is an actual infinite scale-nine recursion, not a claim about all indices.

## Complete reset code: any first residue, return within three lifts

A failure to return in one step is not a terminal obstruction. A second search treats the other marked profiles as intermediate states and retains them precisely enough to glue again. The following are **actual digits** for an even starting index \(n\), not normalized by intermediate parity:

| free first digit | full word returning to F |
|---:|---|
| 4 | \(4,4,11\) |
| 5 | \(5,7,10\) |
| 6 | \(6,6,10\) |
| 7 | \(7,10\) |
| 8 | \(8\) |
| 9 | \(9\) |
| 10 | \(10\) |
| 11 | \(11,5\) |
| 12 | \(12\) |

For an odd starting index replace **every** digit \(d\) in the corresponding even word by \(16-d\). All subsequent input parities are then flipped, so each intermediate transition uses its certified dual and the final profile is again F. Thus from F one is always free to choose the first residue, any \(4\) through \(12\), and can repeat this indefinitely after the prescribed continuation. The checker executes all nine reset words from both actual starting parities, not just their first transitions.

This gives a prefix code with four one-digit words, two two-digit words and three three-digit words, interpreted at each current parity. Starting at the seed 54, the number of distinct F endpoints at depth \(k\) reached by complete codewords obeys \(a_k=4a_{k-1}+2a_{k-2}+3a_{k-3}\), \(a_0=1,\ a_j=0\) for \(j<0\). Different codewords at the same node have distinct first digits, so a complete digit expansion from that seed determines all the cuts of the codeword parsing. The exponential rate is the positive root \(4.5797401\ldots\) of \(X^3-4X^2-2X-3\), still smaller than 9. This **does not allow an arbitrary prescribed string**: continuation digits inside each packet are constrained.

A separate literal check also covers the word \(4,10,5\), yielding \(39785/39786\) from \(54/55\) through two intermediate profiles; this particular probe does not assert return to F.

## Remaining closure test

A complete recursive palette consists of finitely many profiles such that each profile has, for each of the nine residues, a verified transition back into the palette (odd parity follows by duality here). For a finite graph of witnessed transitions, repeatedly delete a profile having some residue with no surviving target; the greatest surviving set is exactly the closed portion of that graph. Failure to survive means an absent certificate, not impossibility outside that graph. The five nonreturning one-step residues above make this distinction visible, even though every first residue now has a bounded reset path. A closed palette would give all intervals of descendants of any base pair; to cover every order beyond a threshold \(n_0\) by this recursion alone would also require marked bases for all \(n\in[n_0,9n_0+3]\).

One genuine obstruction to reusing the **old** interface: in the odd output at \(p=0,d=9\) with old endpoints and only the two protected edges, the singleton 8 needs two connectors. Its only exposed possibilities are 1,17,28; 1 is already locked to 3. The labels 8 and 17 are the same offset \(c=1\) from original labels 1 and 2, which were both set odd in the old trial profile. They have equal output parity under a uniform shift, so cannot meet. This is why end changes and mark polarity, not just more search over the old words, matter.
