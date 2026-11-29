# Twenty-eight complete sheets in one fourth branch

**FINITE-EXACT.** On branch 40 of the rooted degree-57 Moore chart, the 28 even sheets each have a specified neighbor in every one of the 53 exterior intermediate branches. Each sheet reaches every label on each of the three fixed stars exactly once. All 1,484 new edges can coexist. The three original pair boards each generate \(S_{56}\), and the five disjoint packets of joint integer constraints retain full rank over \(\mathbb Z\). A second construction gives 28 complete sheets in branch 2. The two constructions are separate charts. [Executable certificate](deck2_grammar.py) · [Branch 40 data](deck2_branch40.txt) · [Branch 2 data](deck2_branch2.txt)

## Turning an uncolored word into a set of fifty-six-sheet matchings, each half filled

Let the cyclic chart have exterior branch labels \(h\in H=\mathbb Z/56\setminus\{0,28\}\). Its available contact triples are
\[
(x,x-h,x-s(h)),
\]
where \(s\), defined by the signed Skolem triples, permutes \(H\). Fix a source branch \(b\) and sheet zero. A word of 53 triples is *admissible* under the following four conditions.

1. In each coordinate it exhausts the 53 slots left over from the three already specified routes.
2. It avoids the original color \(b\).
3. For each parity of \(x\), the original colors \(h\) used are distinct.
4. For every pair of parities \((h\bmod2,s(h)\bmod2)\), its total number of triples equals the number of colors of that type in \(H\setminus\{b\}\).

**PROVED.** Every admissible word yields 28 simultaneous, complete source sheets in branch \(b\) by permuting the even halves of the exterior branches. The conditions are also necessary for a word obtainable by this specific recoloring, which fixes \(b\) and permutes halves within color type.

Within each type, each original color occurs zero, once, or twice. Every twice-used color appears at one even and one odd sheet. The number of twice-used colors equals the number unused. Pair them arbitrarily and exchange the even halves of each pair. This keeps all three coordinate maps bijective in each exterior branch: the two exchanged sets have the same projected even/odd target coset in every coordinate. Each new branch color now occurs exactly once in the word. Translation by two commutes with all matchings and leaves the source branch fixed. Translating the choices by all even residues fills 28 different sheets in every intermediate matching. The projected covers stay exact under translation. Two different source sheets share no neighbor because every intermediate map is injective on this set. Every remaining short-cycle test involving one source sheet reduces to a collision on its three target boards. The two explicit charts also check the edges directly. For necessity, parity-half relabelings within each type preserve projection uniqueness, the source exclusion, the type counts, and the use of distinct original colors on each sheet parity.

The even-half exchange between cyclic colors \(h,k\) is a sequence of ordinary trades. Its component sheets are cosets modulo \(g=\gcd(56,h-k,s(h)-s(k))\). Since \(g\) is even, take representatives \(0,2,\ldots,g-2\). The function `from_word` implements the grammar with a fixed sorted pairing; both stored words can be recolored by this rule. The saved branch-40 and branch-2 representatives use respectively 14 and 24 ordinary trades. The words were discovered by a local search on bijections between the available first and second coordinates. Its penalties count repeated third coordinates, repeated colors at a fixed parity and surplus type counts.

## The cost of breaking the order-28 translation symmetry

Commutation with translation by two forces every board row to permute the two parity blocks, hence to act as an additive shift on \(\mathbb F_2\). This is a genuine obstruction to a complete degree-57 graph. The distinguished source can support even one complete sheet only if the shifts induced by \(b\) in the first two pair tables both vanish. Indeed, among the 56 rows there are 28 rows with odd shift, so the sum of their shifts is zero modulo two. The punctured row sum forces this total to equal the source shift. For the original cyclic chart the allowed \(b\) are precisely \(2,8,12,14,16,20,36,40,42,44,48,54\). A deck with more than two sheet orbits can act on those orbits nonadditively: the unmodified 14-sheet, translation-by-four seed has rank 55 modulo both 2 and 7 on every pair board. [Local Latin theorem](LOCAL-LATIN.md)

There is a sharper stopping point for the raw 28-sheet construction. Write \(d_{h,e}=t-p_h(t)\pmod{56}\) for the displacement on a sheet of parity \(e\), where \(p_h\) denotes the intermediate-to-first-star matching and the first coordinate is the identity. The sum of the 53 displacements is forced to be 28 for *every* source sheet: the two available coordinate lists have missing triples \(\{x,p_b(x),q_b(x)\}\) and \(\{x,p_b(x),q_b(x)+28\}\). In the selected even-source orbit each intermediate branch uses all sheets of one parity. Any further source sheet must use the opposite parity in every branch. Because the raw half-color assignment separately permutes the original shifts on each parity and fixes \(b\),
\[
\sum_{h\ne b}(d_{h,0}+d_{h,1})=2\sum_{h\in H\setminus\{b\}}h=-2b\pmod{56}.
\]
Both the first orbit and an additional sheet would need displacement sum 28. This forces \(2b=0\), excluded for every exterior branch. Thus these raw 28 sheets block every 29th sheet in their branch. [Two-coordinate residual obstruction](LAST-SHEETS.md)

For the branch-40 example, 18 further component trades retain all 28 sheets while changing the chart. Use each of the original 54 uncolored triples, including the source contact, translate by the even sheet label, and recover its new color from the final chart. The checker verifies that after every sheet's selections are assembled, their union still has 1,484 edges and contains no triangle or square. The final three boards have respectively 560, 632 and 688 defective cells for the ordinary parity coordinate, even when the parity shift on each row is chosen to minimize defects. The executable gives short row words proving their symmetric groups and computes coprime determinants for each joint packet. A 29th sheet on this repaired chart is a separate question. [Three-star group proof](THREE-STARS.md) · [Integral packet theorem](JOINT-CHARACTERS.md)

Run `python3 -B deck2_grammar.py` in this directory. Its `build()` returns the branch-40 chart after all 32 trades together with the 28 complete source neighborhoods.
