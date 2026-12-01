# Lonely Runner covering and a cyclic obstruction in the Moore cap deck

**2026-12-01.** This takes two mechanisms from the old Lonely Runner sessions, not an implication between the open problems. The [13-ratio peel](https://github.com/eliottcassidy2000/math/commit/8ad034df1d57e0e985064f9f6518c8b0cd2ab8dc) keeps the old constraints fixed and counts what can block the next phase. The [pairwise-sum witness](https://github.com/eliottcassidy2000/math/commit/7d2c26c8051023da7d4dafd636c5b8cb4b1be724) and [sharp safe band](https://github.com/eliottcassidy2000/math/commit/02cc3770e33c3b6367885122201a550f3be8c449) make the choice of phase and the endpoint constraints explicit. Here the candidate phases are actual cap labels or factor colors, with no continuous time. The degree-57 statements assume a full cap and do not prove its existence.

## 1. Keep five centers and find a sixth that avoids every witness

Use the [Moore cap matching deck](../moore_cap_richelot_factorizations_20261201/README.md). A full 58-center cap supplies 3,192 rows, each a perfect matching on the 58 centers. A pair label \(p\) occurs in 56 rows. Two disjoint pair labels occur together once or twice, with the extra occurrence exactly when their midpoints are adjacent. Three disjoint pair labels occur together at most once. For a six-set \(S\) let \(w(S)\) be the number of its fifteen possible matchings visible, meaning that all three of its pairs occur in one deck row. Say \(S\) has **no witness** when \(w(S)=0\).

The global ledger is exact:
\[
 \sum_{|S|=6}w(S)=3192\binom{29}{3}=11{,}663{,}568.
\]
Each row chooses three pairs and thereby supplies their six labels; the unique triple witness prevents double-counting a syntheme. Since \(\binom{58}{6}=40{,}475{,}358\), at least **28,811,790 sextets** have no witness. This uses the union bound in its exact incidence form. It does not say the deck rows are independent.

A local count gives a stronger guarantee with almost all labels already fixed. For any five-set \(T\), put \(b(T)\) for the number of edges of the midpoint graph between its ten pair labels. Then
\[
 \sum_{x\notin T}w(T\cup\{x\})=15+b(T).
\]
To see this, a row that covers \(T\) in a six-set must pair four of \(T\) internally, and its partner of the fifth center determines the added label \(x\). There are \(5\cdot3=15\) partial pairings (one unmatched label, two pairs), with one row for each and an extra row exactly when the two paired midpoints are adjacent. A given row supplies only one such partial pairing, since a matching on five vertices has at most two internal pairs.

The induced midpoint graph on the ten pair labels is a **matching**. Indeed for any pair \(p\), all its neighbors are pairwise disjoint as labels, because they belong to its matching row \(F(p)\). The three remaining labels of \(T-p\) accommodate at most one such neighbor. Thus \(b(T)\le5\). Among the 53 choices of \(x\), at most 20 can carry any witness. **At least 33 choices of the sixth center avoid all fifteen matchings simultaneously**, even with five arbitrary centers fixed. One could forbid 32 additional choices and still guarantee a witness-free extension. This is the discrete analogue of the peel's full-window budget, not a reduction of Lonely Runner to Moore graphs.

For a fixed four-set \(A\) there is also an exact two-label ledger. Put \(\nu_4(A)=3+b(A)\), where \(b(A)\le3\) is the midpoint-edge count on its six pair labels. Rows with two internal pairs contribute 27 choices for the extra pair. Rows with one internal pair contribute the single choice of the two partners of the remaining labels. The total individual pair incidence inside the four labels is \(6\cdot56=336\). Therefore
\[
 \sum_{\substack{S\supset A\\|S|=6}}w(S)=336+25\nu_4(A)\le486.
\]
It follows that at least **945** among the \(\binom{54}{2}=1431\) additional pairs work.

In fact, make the 54 remaining centers a graph with an edge \(xy\) whenever \(A\cup\{x,y\}\) has no witness. Its minimum degree is at least 33 by the five-set result, so [Dirac's theorem](https://doi.org/10.1112/plms/s3-2.1.69) gives a **cyclic order of all 54 extra centers** in which every consecutive pair works, including the closing pair. This remains true after deleting an arbitrary extra obstruction graph of maximum degree six, since the remaining minimum degree is at least 27. In particular either alternate matching of this cycle gives 27 disjoint safe pairs. No circular order on the Moore graph is assumed; a safe order is obtained as an output.

### Small model control

In Hoffman–Singleton, the full cap has eight centers. With six fixed, the complementary two must be paired. Their pair occurs in exactly six rows, so **every** six-set has exactly six visible matchings and no six-set is witness-free. The local five-set identity therefore forces \(b(T)=3\) on every one of its five-sets. The replay independently checks this for all 42,000 five-set restrictions of all 750 caps. The degree-57 scarcity is thus a sharp qualitative failure of the small model, distinct from the [remote pentagon failure](../moore_cap_richelot_factorizations_20261201/README.md).

## 2. A pairwise-sum pin for the cyclic matching chart

This part is explicitly **conditional on a particular local chart model**. Suppose a factorization of \(K_{2h}\) is the round-robin one on \(\mathbb Z/(2h-1)\cup\{\infty\}\). An edge between finite labels \(x,y\) has color \((x+y)/2\); the edge from infinity to \(x\) has color \(x\). In the degree-57 cap, the distinguished rainbow matching is required to meet a specified \(h=28\) midpoint-rooted colors \(S\), once each. Let \(a\) be the color of its edge at infinity. Summing all finite vertex labels (zero in the group) gives
\[
 0=a+2\sum_{c\in S\setminus\{a\}}c,\qquad
 a=2\sum_{c\in S}c\pmod{2h-1}.
\]
Thus the candidate at infinity is **forced** and must belong to \(S\). This is an exact modular counterpart to pinning a phase by a sum; it is necessary, not claimed sufficient in general.

For \(h=28\), if \(S=\{b,b+t,\ldots,b+27t\}\) with unit step \(t\bmod55\), the forced label is \(b+41t\), outside the block. Hence the 28 midpoint colors in a cyclic \(K_{56}\) chart **cannot be consecutive in any affine reading of the circle**. More generally, for a block of length \(h\), the forced offset is \(h(h-1)\bmod(2h-1)\); when \(h=2k\) it is \(-k\), outside, and when \(h=2k+1\) it is \(k\), inside. For the cyclic \(K_6\) control, every three-color set is realized by a rainbow matching, as independently enumerated. This is a parity-sensitive difference between genuine finite models.

The obstruction does not say every Moore factorization is round-robin, or that the 28 colors would form a consecutive block. It filters such a search model and motivates asking for restrictions on the actual assigned color sets across overlapping charts. The incidence result of §1 requires neither assumption.

Run `node replay.js` for the Hoffman–Singleton restrictions, cap-ledger arithmetic, the \(K_6\) rainbow control and the modular progression test. Neither the Lonely Runner conjecture nor the existence of a degree-57 Moore graph is resolved.
