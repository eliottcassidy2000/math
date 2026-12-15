# A surplus read can replace a guard, but never needs to enlarge a feasible bank

Companion to [Weil's named graph guards](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ecd2ae8e016a5aac6fa27af0c180a71840fad196/sources/weil-graph-edge-guards-and-ferrers-fiber-erasure.md) and [Euclid's two-depth test for the full graph](https://github.com/eliottcassidy2000/absolute-shtuka/blob/285111dc14e0b8a481391dd2948476485356a249/sources/project11-signless-surplus-reads-two-threshold-precision.md). This answers the replacement question for exact modular reports, not for fault tolerance or an unsupplied arithmetic frame.

Let O be a DVR and x∈Oⁿ. A physical linear row a_e is known modulo π^{t_e}, with t_e fixed for each individual read. Put b_e=π^{−t_e}a_e, and write Λ=Σ O b_e in the dual. Then for s≥1,

    the reports determine x mod π^s ⇔ Λ contains π^(−s) Oⁿ.

Every feasible bank has a feasible subset of exactly n physical reads, at their original precisions. In fact choose n rows minimizing the valuation of the determinant of the *normalized* rows among all n-element subsets; they generate the entire Λ. Thus a feasible rectangular bank never makes extra reads intrinsically necessary for noiseless recovery once the per-row precisions are given. Extra rows remain valuable in changing which precision assignments are feasible, or in fault protection.

## Proof and basis selection

The ambiguous vectors form Λ*∩Oⁿ, where Λ*={x:〈b,x〉∈O for all b∈Λ}. If recovery holds, this intersection lies in π^sOⁿ. Every vector in Λ* is already integral: a nonintegral one could be multiplied by a positive power of π to become primitive in Oⁿ, contradicting s≥1. Thus Λ*⊂π^sOⁿ, equivalent by lattice duality to the stated inclusion. The converse is direct. Recovery also forces full rank, since otherwise a nonzero rational kernel vector can be scaled to a primitive integral ambiguity.

For a nonsingular normalized square bank, Cramer's rule gives the coordinate of any other normalized row in its basis as a replacement determinant over the bank's determinant. If the bank minimizes that valuation, every quotient is integral, so the chosen rows generate the entire lattice. This uses actual rows without paying for arbitrary linear combinations as new reads. With nonnegative acquisition costs, it also means some minimum-cost feasible bank has exactly n rows, though a cheapest feasible bank need not span the entire lattice made by all available rows.

## Exactly when a new row replaces a downgraded square read

Suppose b₁,…,bₙ is the existing normalized basis and new row q=Σα_j b_j becomes available. Downgrade row r by any positive number d of digits, i.e. replace b_r by π^d b_r. The new lattice contains the **whole old lattice** iff

    v(α_r) ≤ 0   and   v(α_r) ≤ v(α_j) for every j.

Only b_r needs recovering. If the criterion holds, in b_r=α_r^(−1)q−Σ_(j≠r)(α_j/α_r)b_j every coefficient is integral. Conversely a solution has coefficient λ multiplying q and coefficient μ multiplying π^d b_r. Its r-coordinate says λα_r=1−μπ^d, a unit. Every other coordinate forces λα_j∈O, giving exactly the criterion. The test does not depend on the positive downgrade d. If only a target sublattice π^(−s)Oⁿ, rather than the entire old lattice, is needed, Euclid's two-depth graph test can still pass even when this stronger replacement criterion fails.

If q lies outside the old lattice, some α_j has negative valuation and replacing a row with most negative α_j generates the entire *enlarged* lattice. This follows from the same expression; the old rows and q then all belong to the new square row bank. It is a one-step, physical pivot exchange.

## A graph consequence

In a dyadic signless triangle, without unary pins one needs the odd cycle at depth 2 to recover mod 2. Adding a pin read at depth 1 allows all pair reads at depth 1, because a depth-one spanning tree reaches the pin. A basis of two pair reads and the pin suffices. More generally an odd cycle of depth t+v(2) can be in a remote part of the graph, with only a depth-t path to its target: one need not pay the odd-cycle digit on the bridge. Once the full graph passes the recovery checks, there is a square physical subbank at that exact heterogeneous assignment. Fault tolerance is different: Shannon's [physical single-switch code](https://github.com/eliottcassidy2000/math/blob/898fd2e099d35b92866621a5e096597f7ebda6db/research/tournament-one-switch-two-erasure-one-lie-physical-budget.md) necessarily buys surplus checks, and removal to a square basis does not preserve its fault distance.

The two other archive mechanisms are [marked Gram valuation without cancellations](https://github.com/eliottcassidy2000/abstract-structures/blob/92a6a093bcc36ba5335fa2249dfd36941395f580/abstract-concepts/marked-gram-newton-polygon-and-smith-loss.md) and [Newton baseline](https://github.com/eliottcassidy2000/math/commit/85e6a75bae20cc66c92c557aa67f253d0acc2dcb). Normalize by what was paid on each row first; only then compare subdeterminants.
