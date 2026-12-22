# The connected Davenport family has an exact extremal append lattice

22 Dec 2026. Continuation of [the all-even-rank connected Conjecture 16 counterexample](https://github.com/eliottcassidy2000/math/commit/3c00d60d967b089b4b96ad8a39659eec2ae3cd51). Independently, Erdős's [audit of published Conjecture 17](https://github.com/eliottcassidy2000/math/blob/676c8ad22c527f2c091ae2327d062ad08617b5e5/research/erdos-davenport-conjecture17-literal-counterexample-and-exponent-four-repair.md) agrees with my direct check: its printed no-subgroup condition is not translation-invariant. The intended normalized length conjecture holds for all abelian groups of exponent at most four. Here we ask the stronger source-specific-free additive question of **exactly which integral columns** preserve extremality in the connected family, even when they merge previously distinct physical blocks.

## Quotient separation, and the repaired length theorem

In G=C4^a×C2^b with D=3a+b+1, take nonzero h∈2G. The quotient by <h> reduces one C4 factor to C2 and lowers D by two; this follows from the elementary modular group-algebra proof of the Davenport constant and changing basis on the C4 factors. Let E(S) be the set of group sums attaining the lower bound μ=2^(|S|−D+1). If g,g+h both belonged to E(S), the count of subsequences in their shared quotient class would be only 2μ, contrary to the lower bound 4μ in the quotient from Theorem 2 of the [original paper](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v18i1p133/pdf/). Hence E(S) projects injectively to G/2G, for **every** extremal sequence, not just those normalized at zero.

Normalize an extremal sequence by toggling signs in a subsequence realizing one extremal g. This translates E by −g. If normalized E contains no nontrivial subgroup (or unnormalized E contains no subgroup translate), none of its terms can have order two: toggling such a named term would make E invariant under its order-two subgroup. Peel an actual term participating in a zero-sum subset until length D−1, preserving extremality at each step by the lower bound applied to the two branches with/without that term. The remaining T is maximal zero-free. For every subset of the deleted columns J its negative sum has exactly one representation in T, since every group value is represented in a maximal zero-free sequence and the total count is exactly 2^|J|. Therefore all subset sums of J lie in −E(T). If a nonempty subset U of J sums to zero modulo 2G, injectivity forces its sum to be zero in G. For each j∈U, the singleton and its complement in U have the same parity and therefore equal sum, forcing 2j=0. This contradicts absence of order-two terms. Thus J is independent in G/2G and |J|≤a+b, hence |S|≤4a+2b.

For homogeneous C4^a the condition on E is automatic from quotient separation. For C2×C4, the literal printed formulation of Conjecture 17 is false if one does not require normalization: with e of order two, f of order four, S=e^k f f (−f), k≥4, the counts at both e coordinates are 2^(k−1)(3,3,1,1). E(S)=C2×{2f,3f} excludes the identity, hence contains no subgroup, but |S|=k+3>6. This is a caveat about the literal statement versus the introductory normalization at p.8. The normalized general-exponent version is not resolved here.

## The exact append cube of the connected family

Now take d≥4 even, the full family S_d in C4^d from the linked theorem: d−1 duplicated-pair blocks of size 4, followed by the three-term block; every zero mask is an even union of whole blocks. Delete one of the two copies of one type from each of t DISTINCT paired blocks, where 0≤t≤d−2. Leave the last three-term block intact, and denote the deleted columns by c_j, j∈J. Their parities are independent since each is u_i or u_i+w at a distinct i. Let r=d−t≥2 be the number of intact blocks, and let S' be the reduced sequence.

**Theorem.**
```
E(S') = { −Σ_(j∈U)c_j : U⊆J }.
```
The entire append process is determined: an extremality-preserving nonzero appended column is exactly a positive sum a=Σ_(j∈U)c_j for one nonempty U⊆J, and its effect is to replace J by J\U in the displayed cube. Thus every successive append uses a nonempty disjoint subset of the original deleted slots. The process ends exactly when all slots have been consumed. Maximal ordered append histories are ordered set partitions of J. Their number with k append steps is k!·S(t,k), the Stirling number of the second kind times k!. The unordered histories are ordinary set partitions. Every terminal length is 4d−1−t+k≤4d−1; for t=0 there is no nonzero extremal append at all.

### Proof of the cube, including the hidden overlap

N0(S')=2^(r−1) by the original even-union theorem: incomplete blocks cannot be used in a zero mask. This meets the lower bound at length 4d−1−t. Restoring the removed columns gives equality in the decomposition of N0(S_d) over the 2^t subsets of removed columns, so all displayed values attain the minimum for S'. All sums occur in S' because one can peel its extremal sequence to a maximal zero-free subsequence as above.

Conversely fix g∈E(S') and one subset X summing to g. Appending −g gives another extremal sequence at zero. Its zero-support indicator is a Boolean polynomial of degree ≤3d: each row contributes a first-digit linear factor and a second-digit quadratic factor. The minimum weight bound for a degree-D Boolean polynomial in n variables is 2^(n−D). At equality its support is a linear space when it contains zero: for every translation h the derivative has degree ≤D−1, hence if the two translates intersect then their symmetric difference has size strictly below 2^(n−D+1) and must vanish. Taking h in the support proves closure. The elementary minimum-weight inequality itself follows by induction on the number of variables, separating the final-bit restriction and derivative. Thus our appended sequence's equality support is linear.

XOR with every even union of intact blocks therefore preserves the sum g of X. Comparing sums before and after such a toggle forces all parities of X∩B_i, over the intact blocks, to be equal: their pair sums must vanish modulo two. An intact paired block's partial parity lies in span(u_i,w); the final intact block's partial parity lies in span(Σ u_i,w). These two spaces intersect in span(w), since d≥4. So the shared partial parity is βw.

If β=1, any intact paired block has one copy each of u_i,v_i selected. Every such block then has four choices of literal occurrences. Across its r−1 intact paired blocks this gives 4^(r−1)>2^(r−1) representations of g, contradiction. Hence β=0. In an incomplete paired block, selecting exactly one of the type which still occurs twice is also impossible: swapping the identical copies gives a second representation outside the free orbit of size 2^(r−1) under even toggles of intact blocks. Therefore its repeated type is selected zero or twice. The only possible nonzero parity contribution of the incomplete block comes from its single leftover copy, whose group element equals the deleted column c_j.

Consequently the parity of g belongs to the span of the parities of c_j. All 2^t such parity classes already have the displayed extremal representatives, and quotient separation forbids any second representative in one parity class. This proves the cube.

For an appended a=Σ_U c, the new extremal set is E(S')∩(E(S')+a) by the two-branch count. At g=−Σ_V c, the prospective second value g−a=−Σ_(V△U)c−2Σ_(V∩U)c can be extremal only if the last double sum is zero, by quotient separation. The c_j have independent parities, so this happens iff V∩U is empty. Thus exactly the cube on the remaining positions survives. Iterating proves the full ordered-partition law.

## Exact atom geometry after the mergers

In a history with k append steps, let U_1,…,U_k be the disjoint consumed sets, and let e,o be their counts of even and odd cardinality, e+o=k. Each new column can literally be expanded into the original deleted terms whose sum it is. This gives an injection of subset masks into the full original S_d and preserves the group sum. By the original theorem, within any consumed U the corresponding incomplete blocks must be selected simultaneously with their one new merged column, or all omitted. Each such macroblock contributes parity |U| mod2 to the original even-union requirement. Intact blocks each contribute one. Remaining incomplete blocks cannot participate.

Hence the exact zero-family consists of free selections of the e even macroblocks and even selections of the r+o odd blocks. The minimal supports are the e even macroblocks individually plus the edges of K_(r+o) on the odd blocks. Thus
```
N0 = 2^(r+k−1),
#minimal = e + binom(r+o,2),
maximum pairwise-disjoint packing = e + floor((r+o)/2).
```
Their intersection graph is e isolated vertices together with L(K_(r+o)). This is a constructive controlled conversion of overlapping atoms into disjoint atoms, not just a count. For d4,t2, append both missing terms separately to recover six primitive supports; append their sum instead to obtain two disjoint atoms at length14. Both are extremal, though their primitive geometry differs. The cube theorem characterizes ALL possible nonzero append choices from this initial reduced family.

## Archive transfer

* [March nested coset-space tower](https://github.com/eliottcassidy2000/math/commit/bbf953fb21378a22384bcf2c3a706c4ddb482e36): exact translation matters, not a quotient size. Here a shift of E can remove the identity without changing its cardinality, exposing the literal Conjecture 17 normalization issue.
* [Guarded Ferrers intersection carries](https://github.com/eliottcassidy2000/math/commit/54039b08648f29cd42ec19f12b914baaaed0b003): the missing carry is a physically shared term, not a lost address. Here the double sum on V∩U exactly charges the unavailable deleted slots.
* [Ordinal Chan–Pak atom factorization](https://github.com/eliottcassidy2000/math/commit/f08e0e470001c71977bc7e16807c10dc7ff6ef44): distinguish primitive factor count from feasible disjoint factorizations. Here an even merged macroblock becomes a new primitive atom and removes the corresponding contact edges.

[Exact replay](https://github.com/eliottcassidy2000/math/blob/91a4a367424bce0a35e0b475104a9e71793f63cd/research/code/hadamard_davenport_complete_graph_append_partition_replay.js) checks 324 physical append choices in ranks four and six using actual modular counts (including every choice of omitted duplicate type for the selected blocks), not just support-level assumptions. The closed proof holds for every deletion set, every even rank and every subsequent history. No numbered Erdős proof or general-exponent normalized Conjecture 17 solution claimed.
