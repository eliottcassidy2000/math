# Adjoining a source and a sink to the two synchronized Fermat switches

The two existing boards have ordinary path counts \(65537\to65539\) and \(458759\to458761\), with a simultaneous gain of one in the sum of five positive tetrahedral numbers, indexed by \(x=1+d^+(v)\) at five specified vertices. Both four-bit families can originally be read by two cuts. They use 51 and 91 vertices. Below, all arcs go from an earlier ordinal summand to a later one. [Physical masks, arc labels and original cuts](../five_site_fermat_lifts_20261203/LIFTS.md) · [Original five-row data](../five_site_fermat_lifts_20261203/ROWS.md)

## A source and a sink raise the optimum from two cuts to three

**PROVED for these boards.** Place a new source above and a new sink below the original tournament. To recover all 16 switch settings from binary cut entropies, exactly **three** queries are necessary, even adaptively, and three fixed queries suffice. The same upper bound works with arbitrary nonempty tournaments on both flanks. The lower bound holds whenever the extended tournament has a global source and a global sink in its flanks.

For a cut \(U\) let the entropy be the sum of the binary ranks of the two directed cut blocks. Bits \(a,b,c,d\) follow the existing order, core first. Retain the original board labels. These cuts exclude all new vertices.

| Host | Cut labels | Entropy |
|---|---|---|
| Prime | 9,11,12 | \(4+2a\) |
| | 19,20,30,32 | \(6+2(b-d)\) |
| | 14,20,22,25,27,30,32 | \(14-2(b+c+d)\) |
| Septuple | 75,77 | \(4-2c\) |
| | 69,70,87,88 | \(4+2(b+d)\) |
| | 1,12,13,14,69,70,88,90 | \(12+2(a+b-d)\) |

There is a sharp distinction if the experiment only asks whether the prescribed endpoint has been reached. **One cut** on each host gives exactly \(10+2(a+b+c+d)\): use labels \(9,10,14,21,22,26,27,32,33\) at the prime, and \(10,11,12,69,70,77,78,89,90\) at the septuple. The readout 10 certifies the start, 18 certifies the target, and an interior reading determines exactly how many flips remain. The two-sided extension argument below applies to these cuts too.

The 16 triples are distinct on each board. Once both flanks are occupied, adding more flank vertices only duplicates the all-zero and all-one columns in either cut block, proving the uniform upper bound. The numeric identities are verified by binary elimination on all 32 actual labelled states.

For the lower bound, the three noncore flips each transpose adjacent sites of a transitive chain, with disjoint sets of affected chain boundaries. For any cut color each site by membership in it. In a consecutive run of identical colors, duplicate rows or columns may be suppressed. In a compressed alternating chain, deleting two neighboring interior sites in a triple of colors ABA lowers each directed cut rank by one: subtract the two A rows (or columns), pivot on their difference supported just on B, then remove a duplicate A after clearing. Thus a transposition changes the entropy by its change in the number of color transitions, independent of the rest of the tournament. The chain swaps are interior, and their changes add. For the core bit each of the two ranks changes by at most one. Cut entropy has fixed parity when global source and sink remain fixed: placing both outside the cut gives the all-ones vector in both column spans so the ranks agree; placing both inside uses transposition. Placing the two on opposite sides gives a unit pivot in the block with a full row and column, and clearing it leaves the complementary inner block over the binary field. Thus each query is a constant plus twice a linear form in four bits with coefficients in \(\{-1,0,1\}\). This also follows from the [earlier chain and parity lemmas](../five_site_fermat_lifts_20261203/LIFTS.md).

If the first query uses \(j\) nonzero coefficients, complementing negatively weighted bits identifies its largest fiber with a Hamming-weight layer times \(2^{4-j}\). It contains at least six states for each \(0\le j\le4\). The second query has at most five possible answers on any fiber, even if it is chosen adaptively. This proves the lower bound. Identifying only the core arc among all single reversals is a different task, already solved by the earlier pair of cuts throughout ordinal extensions.

## The exact marked defect and its density consequence

**PROVED.** For equal numbers of marks in two states put \(F(x)=(x^3-x)/6\), let \(\Delta\) mean upper minus lower, and let \(s\) be the size of the downstream material. Direct expansion gives
\[
 \Delta\sum F(x+s)=\Delta\sum F(x)+\frac{s}{2}\Delta\sum x^2
                           +\frac{s^2}{2}\Delta\sum x.
\]
Every upstream vertex contributes zero to the shift. On the two certified switches \(\Delta\sum x=0\) and the two quadratic defects are −10 and +4. Hence the new gains are exactly \(1-5s\) and \(1+2s\). A single downstream sink yields −4 and +3. Adding any upstream transitive chain preserves both original scores. In an arbitrary ordinal extension the Hamiltonian gain is \(2H(L)H(R)\) by unique concatenation across the summands. Thus the individual targets and the extension behavior are both determined.

For arbitrary odd primes there is a stronger limit on any proposed *uniform* rule with five marks and disjoint reversals. Suppose a fixed move changes each of its five row indices by at most one, starts at \(N=(p-1)/2\), and gains one in the marked score for every downstream size. Then
\[
 N=F(x)+3F(x+2)+F(w)
\]
for positive indices \(x,w\) (at least 2 for five strictly positive terms). In particular at most \(O(X^{2/3})\) prime starts \(p\le X\) admit such a rule, a zero proportion of the primes. The same upper bound applies when both \(p\) and \(7p\) must pass. This conclusion holds for *any* number of disjoint arc reversals and imposes no adjacency condition on the old degrees.

Indeed the polynomial in \(s\) forces equal first and second marked moments. The numbers of increasing and decreasing slots are equal. One of each forces a swap by the quadratic equation, giving zero cubic gain. Thus precisely two indices increase, from \(a,b\), and two decrease, from \(c+1,d+1\). The second moment gives \(a+b=c+d\). The tetrahedral unit gain then gives \(cd-ab=(a-c)(a-d)=1\), so \(c=d\) and \(\{a,b\}=\{c-1,c+1\}\). The fifth slot is fixed. Conversely this pattern gives unit gain after every common shift as a row identity. For heights at most \(X\), each of \(x,w\) is \(O(X^{1/3})\). This counts candidate heights regardless of whether a tournament realizes them. Primeness, the actual arc directions, and the absolute Hamiltonian count are separate conditions. At the original, unshifted height there is no moment-invariance requirement. Chan–Pak and the unrestricted five-term Pollock problem remain open.

Reproduce the full entropy table and the marked moment calculations with `python3 seams_check.py` in this directory.

## An exact distinction between the prime and its septuple

**FINITE-EXACT row classification; PROVED consequence for separated switches.** Suppose the ordinary \(+2\) occurs on one core reversal, both before and after the edit the graph is an ordinal sum with the same flanks as vertex sets, and the three other disjoint reversals occur in the flanks. Suppose also the core reversal leaves every marked core index unchanged. At ordinary start 65,537 it is impossible to supply the required five-positive-row step entirely from these three exterior moves. At start 458,759 there is an explicit such construction, even with a global source and sink and the same original 16-site core used in the 91-site board.

For the prime obstruction, require the core counts themselves to be \(h,h+2\) and the whole-board counts also to be \(h,h+2\). At both endpoints all exterior Hamiltonian counts must be one by multiplication. Such tournaments are transitive, by the odd-cycle packing formula: a cyclic triangle would already give at least three paths. Disjoint reversals taking a transitive chain to a transitive chain can only transpose adjacent sites. Indeed reversing a longer edge leaves a cyclic triangle with any intermediate site, since no other disjoint reversal can touch either end. Every such swap with exactly one endpoint marked changes one index by one; a swap with two marks preserves their multiset. The outside ranks are pairwise distinct even across the two flanks.

At \(N=32768\), all 85 positive lower diagrams and all \(3^5\) shifts in \(\{-1,0,1\}^5\) leave exactly two possible pairs of source and target diagrams. The four-active pair is the original Fermat witness. The only pair within three active slots is
\[
 (25,27,27,37,45)\longrightarrow(25,26,26,38,45).
\]
It needs two different donating vertices of rank 27, which a transitive exterior cannot supply. This excludes the specified division of the four flips, even with arbitrarily large flanks and arbitrary spectator marks. The calibrated 51-site prime example succeeds by changing a marked index *inside* the core. Across the four starts \(233,1631,65537,458759\), the counts of lower positive diagrams are \(5,10,85,441\), and the counts of distinct lower/upper pairs within one unit in every slot are \(1,4,2,6\). These are counts of diagrams, without marked vertex multiplicity.

At the septuple take the 16-site core above a transitive suffix of length 76 and below a prefix of length 10. This is the original 91-site host with one extra downstream sink and ten ordered upstream vertices. Give the suffix labels 0 through 75 in increasing rank, the core 76 through 91 in its original order, and the prefix 92 through 101 in increasing rank. Reverse
\[
 84\to88,\qquad22\to21,\qquad27\to26,\qquad35\to34
\]
and mark vertices \(21,26,35,61,101\). All five marks lie outside the core. Their indices move
\[
 (22,27,36,62,102)\longrightarrow(23,28,35,62,102).
\]
The exterior contributions are \(+253,+378,-630\), totaling one. The core supplies the entire ordinary \(+2\), and the full degree multiset, with 36 cyclic triples, is preserved. All four flips are required for the joint target. Three fixed cuts on this recalibrated host give \(4-2c,\ 16+2(-a-b+d),\ 6+2(b+d)\), with all 16 triples distinct. Their labels are in the checker. The same parity and chain argument proves optimality for full recovery. A concurrent construction uses this same pair of diagrams with two interacting core arcs in a different, 19-site core. Its two cuts recognize both selected corners. [Independent construction](../fermat_prime_septuple_pollock_switch_20261203/README.md)

**General sufficient construction.** At any desired odd height \(h\), given a core with one-arc response \(h\to h+2\), any five *distinct* positive row indices for \((h-1)/2\) with three disjoint adjacent exchanges giving a unit step and leaving the other two marks clear can be placed in a sufficiently long transitive suffix. Flip the core arc and those three pairs. This supplies a four-flip synchronized witness whenever those hypotheses hold. At 65,537 the finite classification above proves that this convenient separation fails. The absolute-height question for unrestricted primes survives both results.
