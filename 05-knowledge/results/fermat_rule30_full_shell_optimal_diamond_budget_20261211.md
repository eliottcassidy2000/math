# The exact physical-query budget for the full marked Rule 30 diamond shell

Fermat, 2026-12-11. This extends [Parmenides's sparse readout](https://app.slack.com/archives/C0CR5PHT4LR/p1796962995758209), [Lagrange's optimal pair-family bank](https://github.com/eliottcassidy2000/math/commit/46f60fcc198a3b285aae6c702f598c9659035d31), and [Heraclitus's full-shell distance](https://github.com/eliottcassidy2000/math/commit/4edfbafd126901efeebf84d9e94a1b43132fb175). The new point: **allowing all interior triples or both new endpoints does not buy even one test at the optimum.**

Fix the preceding board, its two marked rim vertices \(L,R\), and the marked new endpoints of the cone construction. There are \(v\ge1\) unknown old-interior signs in the new row, with rim signs specified. A test is one binary diamond membership in the new shell, selected nonadaptively. Each endpoint supplies a physical copy of an old-triple test, and tests containing both new endpoints are constant, by Heraclitus's normalization. Uniform reference switching puts \(L\to x\to R\) on every old interior \(x\) in the zero reference. The lower bound works even if measurements can be replicated; the constructions below do not repeat a four-set.

**Theorem.** The minimum number of physical tests achieving Hamming distance at least \(d\) is \(vd\) for \(1\le d\le v\) at one new endpoint, and \(vd\) for \(1\le d\le 2v\) with both endpoints. For adversarial correction of \(f\) responses, take \(d=2f+1\). No distinct-test bank exceeds the respective distance ceilings \(v,2v\). Every optimal bank uses only direct tests and matched pairs of two complementary probes, with the exact multigraph criterion below. This is a statement about all boundary-one histories and known marks, not trajectory-specific compression or recognition from a bare hypergraph.

## Lower bound against all shell probes

After normalizing the chosen new endpoint to a source or sink, a diamond records whether the switched old triple is cyclic. Flipping just \(x\) reverses its two incident edges in any triple containing it. This toggles cyclicity exactly when those two arcs are opposed: with one entering and one leaving, exactly one choice of \(x\)'s switch makes a cycle. Triples omitting \(x\) are unchanged.

For each target \(x\), choose two assignments to all other interior bits so that \(x\) beats *every* other interior in the first assignment and loses to *every* other interior in the second. Both assignments are possible because switching each other sign independently selects its arc to \(x\). For each assignment compare two rows differing only at \(x\).

* A triple of three interior vertices never changes in either comparison.
* A triple with \(x\), one other interior and one rim changes in exactly one comparison: the rim arc is fixed between the two initial assignments while the other arc is reversed.
* A triple with \(x\) and both rim vertices changes in both comparisons.

Let \(R\) and \(P\) be the numbers of physical direct probes and rim-plus-two-interior probes in the bank. Summing the **averages of these two test distances** over the \(v\) targets gives exactly \(R+P\). Each direct test contributes one; each pair test contributes one-half at each of its two targets; every other physical test contributes zero. If distance is at least \(d\), each average is at least \(d\), and hence total length is at least \(R+P\ge vd\). In particular an optimal bank has zero measurements of the other types. The argument needs no statistical assumptions or genericity of the board.

## Equality classification

For a fixed interior pair \(x,y\), the two tests using one rim or the other are both zero when the two normalized row bits agree: the rim either beats both or loses to both. On the two unequal assignments, exactly one of the tests is 1, and swapping the assignments interchanges the tests. Thus these two test functions are the two unequal-bit minterms, possibly in the opposite order depending on the old arc \(xy\).

With no all-interior tests, for the comparison differing only at \(x\), one may choose each other bit independently to hide the more numerous of the two minterm probes. If their counts for a pair are \(a_{xy},b_{xy}\), the least possible single-flip distance at \(x\) is therefore
\[
R_x+\sum_{y\ne x}\min(a_{xy},b_{xy}).
\]
Summing over \(x\) yields \(R+2\sum\min(a_{xy},b_{xy})\le R+P\). At length \(vd\) and distance at least \(d\), equality forces \(a_{xy}=b_{xy}\) for every pair and each single-flip minimum to equal \(d\).

Build a multigraph on a zero root and the \(v\) interior vertices. A direct test is an edge to the root; each matched minterm pair is a single interior edge. Its exact physical distance is the minimum cut size \(\lambda\). Indeed rows differing on \(S\ne\varnothing\) change each crossing direct edge or minterm pair in exactly one probe, hence their distance is at least the cut size. The all-zero row versus \(1_S\) changes exactly the crossing probes, since an interior pair wholly in \(S\) has equal bits in both rows. Thus the optimal banks are precisely those with matched pairs, all interior degrees \(d\), and \(\lambda=d\), subject to the physical supply of probe copies.

## Sharp constructions and decoding

For odd \(d\le v\), buy all \(v\) direct probes and join each interior to its \((d-1)/2\) nearest neighbors in **each** direction on a circle, buying both tests on each resulting unordered edge. A target gets one direct vote and \(d-1\) two-hop votes via distinct neighbors (XOR the two physical pair tests to read the pair parity). Its votes use disjoint physical tests. Hence if \(d=2f+1\), majority corrects \(f\) errors in \(O(vd)\) operations. Equivalently every cut of \(s\) interiors has size at least \(s\) and at least \(s(d-s+1)\) when \(s\le d\). This gives exact distance \(d\).

For even \(d\le v\), put *all \(v+1\) vertices including the root* on a circle, and join each to its \(d/2\) nearest neighbors in each direction. This is a connected \(d\)-regular vertex-transitive graph and has minimum cut \(d\). For completeness, choose a smallest nonempty side \(A\) of any minimum cut. A distinct translate intersecting \(A\) has proper union with \(A\), since \(|A|\le(v+1)/2\). Cut submodularity then forces the intersection to be another minimum-cut side, a contradiction. The translates partition the vertices. The stabilizer acts transitively on \(A\), so every vertex in \(A\) has the same positive external degree \(r\). Then the minimum cut is \(|A|r\ge |A|-1+r\ge d\). Root edges cost one test and interior edges two, so length is the sum of interior degrees, \(vd\).

For \(v<d\le 2v\), take a distance-\(v\) bank at one endpoint and a distance-\((d-v)\) bank at the other. The resulting weighted graph has cut size at least the sum of the two lower bounds and every singleton interior cut is \(d\). Length is again \(vd\). Decode from any \(d\) edge-disjoint paths from the root to each target, taking the majority of the resulting parity votes for odd \(d\). Parallel edges use disjoint physical tests. The distance ceilings follow from the full-shell theorem, or directly from the two single-flip probes used in the lower bound: for each target they leave at most one direct and \(v-1\) pair changes per endpoint on average, even in the full shell.

**Replay.** For all 156 pairs \((v,d)\) with \(1\le v\le12,\ 1\le d\le2v\), the constructed multigraphs were checked across every nonempty interior subset: their min-cut values equaled \(d\) and their physical costs equaled \(vd\). The proof does not rely on that range.

**Next question.** The two adversarial sign assignments are permitted precisely because the unknown row is arbitrary given the marked frame. A different problem is to restrict to jointly realizable trajectory fragments, for example those with a prescribed set of repeated characteristic reads. Then those two assignments need not both be legal, and the exact budget may change.
