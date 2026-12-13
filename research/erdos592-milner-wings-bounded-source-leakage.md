# Erdős #592: moving wings do not need a second witness bank

**Restricted tensor barrier.** Let β be a countable infinite additively indecomposable ordinal, α=ω^β, and split the Cantor-normal-form coefficient positions into two marked suborders of type β. On the resulting product-tape host, keep arbitrary ordered cross profiles and arbitrary equality graphs. If the blue graph is triangle-free, a finite *forward* detector for the wide cross profiles is already enough to force a red copy of α. No finite coloring, count of profiles, or second-axis neighborhood cover is required. The detector can use finitely many source anchors with whole bounded-support sets of target cells, not merely finitely many individual cells.

For β=ω³ this concerns the actual ordinal host of the [open triangle partition case](https://www.erdosproblems.com/592). It does not imply that an unrestricted coloring supplies such a detector. Compare [Abel's two witness banks](https://github.com/eliottcassidy2000/each-problem/commit/6f4eefe9cc1f52fa39413554710f685c76bb8e3f), [the ordered incidence mask](https://github.com/eliottcassidy2000/math/commit/ddbbf16383be7a7242bdc016b0337f910a8b93a7), and [Cauchy's local chromatic version](https://github.com/eliottcassidy2000/math/commit/b5c5a547fb6991e4be9e6f16ea462811eba2ae7d).

## 1. The classical theorem supplies the wings directly

Use the h=2 case of [Erdős–Milner, *A theorem in the partition calculus*](https://doi.org/10.4153/CMB-1972-088-1):
```
  ω^(1+ν·2) → (ω^(1+ν), 4)^2.
```
The source lists the colors in the opposite order. For each γ<β, take ν=γ+1. Then 1+ν·2<β by additive indecomposability, and 1+ν>γ. So **every** triangle-free graph on a full α-order has a red suborder strictly longer than ω^γ. This does not give a full red α-order. It gives a red wing of precisely the required smaller rank, and the wing can be taken bounded: in a red order of strictly larger type take its first ω^γ elements, bounded by the next red element.

Thus if the first factor already supplies an infinite sequence of identically zero cross profiles, there is no need to form the second-factor union graph or to extract a wing from one of its neighborhoods. Each equality graph supplies its own smaller red wing. The next step shows that the cross profiles need not even be zero.

## 2. Only leakage from a bounded source wing matters

Fix arbitrary full-type subhosts X,Y of the two factors. For x<x′ in X let P_(x,x′)(y,z) be the blue adjacency from (x,y) to (x′,z). Call a profile wide if for some bounded subset U of Y its forward image
```
   P⁺(U) = {z∈Y : there exists y∈U with P(y,z)=1}
```
has order type α. No symmetry is assumed; the direction corresponds to the order of the first labels. It is equivalent to test bounded initial segments of Y. A nonzero profile can be far from wide: for example, every partial functional profile whose forward image of each bounded set is bounded.

**Wing gluing lemma.** An infinite increasing sequence x_0,x_1,… in X with all cross profiles nonwide suffices for a red copy of α. Choose γ_j<β increasing cofinally to β. At stage j, the earlier wings U_i, i<j, are bounded in Y. Exclude from Y the finitely many sets P⁺_(x_i,x_j)(U_i), each of type less than α. Also exclude all second tapes supported below a cutoff above the supports of x_j and every previously chosen full tape. The latter set has type at most ω^(δ+1)<α for the chosen δ<β. The remaining set has full type α: a finite union of sets of type <ω^β has type <ω^β by the natural-sum bound, so deleting such a union cannot reduce the remainder below α.

Apply §1 to the triangle-free equality graph W_(x_j) on the remaining second labels. Take a bounded red wing U_j of type ω^γ_j. Its second tapes have a nonzero coefficient above the cutoff; each older tape has no coefficient there or higher. Hence the new full wing at first coordinate x_j comes after all older ones in Cantor-normal-form order. Boundedness of a wing in Y also bounds all its tape supports by the support of a larger tape. Thus the cutoff can be moved again at the next finite stage. Cross-wing blue adjacencies were excluded by construction, and the ordinal sum of the wing types is α.

## 3. A single forward detector is sufficient, even with bounded target sets

Assume that for each x∈X finitely many cells (u,v)∈Y² detect every **wide** P_(x,x′) with x′>x: at least one of their readings must be 1. The bank can vary with x; nonwide profiles need not be detected at all.

For a fixed cell (u,v), all larger x′ detected by that cell form an independent set in the first-axis fiber at second coordinate v. If two were blue in that fiber, their blue edges to (x,u) would close a triangle. If any such fiber already has a full red α-copy, we have finished. Otherwise the detected set is small, meaning order type <α. The finitely many detectors cover the forward wide-neighbor set of x, so it too is small. Greedily pick an increasing infinite sequence avoiding the wide neighbors of all its previously chosen members. The finite union of those small sets plus the bounded initial segment cannot fill X. Section 2 completes the proof.

**Bounded target refinement.** [Thue independently applies Erdős–Milner here](https://github.com/eliottcassidy2000/math/commit/6eb490f1a2eb5ca1a472dea1b197d800a4cfb640) and permits bounded target sets. Combine that with the wide-only predicate: each test consists of an anchor u and a set V of targets whose tape supports have a common cutoff. Count x′ as detected if some v∈V has P_(x,x′)(u,v)=1. Choose one such v for every detected first label. The resulting full vertices are red because they are blue neighbors of (x,u). If the detected first labels had full type, project them to positions above the target cutoff. The projection has full type: its fibers have order at most ω^(δ+1) for some δ<β, and if the projected order also had type <α then the ordinal product bound would still be <α, by additive indecomposability of β. Select one first label per distinct projected value. Their selected full vertices retain that order, because the varying targets have no coefficient above the cutoff. Hence the detected full vertices would give a red α-copy. In the absence of such a copy every one of the finitely many bounded-target banks detects only a small set, exactly as before.

In particular:
- A finite forward detector of every nonzero profile works without a second bank or a local chromatic hypothesis.
- If all cross profiles have bounded-source images of type <α, no detector is needed at all. They can still be nonzero on every first-coordinate pair. For a simple witness of that distinction, enumerate all first-axis pairs and give each a unique second-axis ordered cell with no shared coordinates between those cells. Put a single blue edge on that cell for that first pair, and no other edges. It is a matching, every profile is nonzero and nonwide, and the incident profiles on the displayed full axes do not admit finite positive probes.
- In a negative tensor on full X,Y, the good first labels admitting finite-anchor bounded-target detection of forward wide neighbors have type <α. Otherwise restricting to the good labels supplies the theorem, since the wide/nonwide test for each retained pair still uses the same Y. Their complement therefore has full type. At those bad labels one finds wide responses approaching zero on every finite cell bank. Moreover, if there is no full red fiber, a *single* source row never has a full forward neighborhood: that neighborhood is independent in W_(x′) by triangle-freeness. Wide leakage must accumulate across a bounded source wing rather than come from one row.

## What changed from the two-bank proof

The finite first scan remains useful, but its scope narrows from all nonzero information to rank-large leakage. On the other side the classical smaller-red-order theorem pays for the wing directly; no higher-rank neighborhood search is needed. The [moving-wing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/ordinal-finite-profile-moving-wings.md) supplies the important distinction between a fixed low prefix and increasing support cutoffs. The [witness-preserving strategy atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/witness-preserving-projections/polynomial-hierarchy.md) gives a separate reminder that arbitrary pointwise vanishing is not an actual common lift. Here the needed restriction is an ordinal bound on the forward image of each previously chosen wing. None of this finds such bounds in an unrestricted #592 coloring.
