# Exact noisy repair of a Ferrers diamond fiber

Extend [Shannon's one-anchor Ferrers quotient](shannon_rule30_rail_diamond_ferrers_fibers_20261211.md) in the **sentinel-read model**: a query reads one chosen residual cell, with distinct sentinel copies allowing repeated reads of the same cell; at most f replies in total are adversarially wrong. The original diamond ledger is given correctly. This is not a lower bound for arbitrary additional tournament probes or a claim about which boards appear in the single-seed Rule 30 orbit.

**Proved.** For a full t-by-t Ferrers fiber, the exact worst-case adaptive query count is

    (f+1)(2t−1)+f,     t≥1, f≥0.

The exact nonadaptive count is (2f+1)t². More generally for an arbitrary interval of Ferrers ideals, the nonadaptive count is exactly (2f+1) times its number of undecided cells, even when some corner configurations are already excluded. These counts distinguish the hidden boundary's adaptive repair from brute scan of the residual area.

## Physical sentinel read and upper bound

In Shannon's column 10 diamond read, append a known-zero sentinel row below the original rows on the same rail. Its mixed four-set with the main anchor, one original row vertex, and the chosen column vertex returns exactly that cell bit. Multiple known-zero sentinel rows give distinct four-sets reading the same cell. Thus 2f+1 sentinel copies realize the repeated-cell model; no claim is made that these sentinels are already present in the original automaton board.

Read an ideal in the product order on [t]×[t] by the staircase walk: start at (1,t), and if the bit is one then i-th row entries to its left are known ones, so move down to the next row; if zero, then entries below it in the column are known zeros, so move left. The walk exits after at most 2t−1 queries. This also works on a known subinterval by skipping determined cells.

At each step let r be the remaining error budget, initially f. Read that cell until one value has appeared r+1 times. It must be the truth. If e opposite replies were seen, reduce the error budget to r−e and continue. Each decision uses r+1+e replies, and the sum of the e's is at most f, giving at most (f+1)(2t−1)+f. This spends the error budget only once across the whole staircase, rather than budgeting 2f+1 separately for every visited cell.

## Matching lower bound

Choose the staircase I={i+j≤t+1}. Its maximal included cells number t and its minimal excluded cells number t−1. Each such cell can be flipped on its own, producing another legal staircase. Thus there are D=2t−1 neighbors of the chosen I differing from it in just a different one of those cells.

On the all-honest record for I, each such cell must be queried at least f+1 times: otherwise its single-cell alternative could have supplied the same replies with at most f errors. If f>0, follow the honest record up to the last first-(f+1)st query among these D cells. At this time at least (f+1)D queries have been used. Answer this query according to that cell's alternative, and continue giving the alternative's bit on the next f−1 queries of that cell, answering honestly on all other cells. Throughout, the original I spends at most f errors and the alternative spends the f honest replies given before divergence. No other cell distinguishes the two. This forces at least f further queries after the divergence before certainty is possible. The f=0 bound follows from the honest record alone.

For the nonadaptive bound, any undecided cell z in an ideal interval [I_0,I_1] occurs as the only difference between two permitted ideals: use I_0 together with all strict predecessors of z and then add z. If the fixed bank reads z at most 2f times, those two words have overlapping radius-f answer balls. Thus each needs at least 2f+1 reads; majority everywhere attains the sum.


## Elongated residual rectangles: fixed noise has no leading multiplier

For an m-by-n full Ferrers rectangle, m≤n, put L=ceil(log₂(1+n/m)). With fixed f, let Q be the exact worst adaptive query budget. Then

    log₂ binom(m+n,m) + f log₂(1+log₂ binom(m+n,m)) − O_f(1)
       ≤ Q ≤ mL + O_f(m+√(mL)).

In particular if n/m→∞, Q∼m log₂(n/m), even with f adversarial errors. This contrasts with the exact square budget's factor f+1.

For the upper bound divide the columns into at most m consecutive groups of width at most ceil(n/m). Use the known staircase method on the up to m group end columns, with reliable majority reads, at cost O_f(m). This brackets each row's last one within its one undetermined group, leaving at most L+O(1) ordinary binary-search queries per row. Make tentative blocks of at most ℓ binary-search comparisons. At the end of a block, verify its resulting bracket by reliable sentinel comparisons at its two boundaries (missing physical boundaries are already known). If bracket verification fails, undo the block and replay it with reliable majority. Each failed block used at least one distinct lie, since its starting bracket was correct and reliable boundary tests never err. Therefore the total budget is mL+O_f(m+mL/ℓ+ℓ). Choose ℓ=min(L,ceil(√(mL))), counting short rows directly, to obtain the stated bound. At most 2f+1 distinct copies per cell suffice even when a noisy comparison is revisited: keep every recorded reply at each cell and extend that cell's record to 2f+1 only when a reliable majority is requested. Reuse the resulting certified bit thereafter; this cannot increase the query tally.

For the lower bound pad any adaptive tree to its worst depth Q with dummy decisions (answers can be ignored). For each staircase, its transcripts arising from distinct subsets of at most f lying positions are distinct: look at the first answer index at which the chosen subsets differ, with the adaptive path identical until then. Transcript sets for different staircases are disjoint by correct decoding. Therefore binom(m+n,m) Σ_(j=0)^f binom(Q,j) ≤ 2^Q. This gives the stated logarithmic penalty after the noiseless information bound, with the harmless O_f(1) term covering small Q. The estimates log₂ binom(m+n,m)=m log₂(n/m)+O(m) and L∼log₂(n/m) prove the asymptotic.

## Fresh archive lenses

* [Two triangles, one staircase lattice](../../07-reflections/the-god-tridiagonalized-two-triangles-one-lattice.md): the boundary rather than the area is the operational geometry. Here the two adjacent antidiagonals supply every independent flip.
* [Guarded native adaptive observers](session44_guarded_native_moves_20261023/actual-guards/ADAPTIVE_OBSERVERS.md): reuse the exact residual information before buying a new query. Here verification consumes errors and changes the cost of later probes.
* [Session 201 independent central arithmetic audit](../../session201/central-arithmetic/audit/independent.py): separate a known invariant from a literal distinguishing test. The lower bound exhibits physically different cell values with every other direct read unchanged.
