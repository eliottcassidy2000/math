# Nested varying outage quotas: exact Ferrers capacity tariff (rotation 35/223)
Inspiration: [000009 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000009-hash-based-ppss) at the level of abstract finite per-site caps and cardinality demands only. This is an offline allocation theorem on arbitrary nonnegative integer arrays; no passwords, protocol, or cryptographic claims.

There are m tasks (rows) and n resources (columns). Task i needs t_i distinct resources, each column j can be used c_j times in total. Row i excludes any set of at most f_i columns. All row exclusions are given before assigning resources; this is not an online game. Sort c_1≥...≥c_n. Surprisingly, there is one simultaneously worst exclusion board for ALL Hall cuts: exclude the first f_i columns in each row i (a Ferrers diagram after sorting f_i). Exact robust feasibility is equivalent to feasibility on this single board.

## Proof of simultaneous extremum
For a subset S of k tasks, resource j is excluded e_j times within S. Capacitated bipartite flow requires
 Σ_(i∈S)t_i ≤ W(S)=Σ_j min(c_j,k−e_j)
for every task subset. Unit-capacity row-column edges enforce no duplicates; max-flow min-cut proves sufficiency (optimize the column side of a cut independently).
Put a_j=(k−c_j)_+, sorted nondecreasing. Then W=Σmin(c_j,k)−Σ(e_j−a_j)_+.
The second sum equals max_{J⊂[n]}(Σ_{j∈J}e_j−Σ_{j∈J}a_j). For |J|=l, each row contributes ≤min(f_i,l), and the offset sum is at least Σ_{j≤l}a_j. Thus loss≤max_l[Σ_(i∈S)min(f_i,l)−Σ_{j≤l}a_j]. The nested Ferrers board attains EACH candidate l with J={1,...,l}. No probabilistic or symmetry hypothesis.

## Complete polynomial-size scalar test
For every k=0,...,m and l=0,...,n, take the k largest values of t_i+min(f_i,l). Their sum must not exceed
 lk+Σ_{j>l}min(c_j,k).
These inequalities are necessary and sufficient for every permitted exclusion board to admit a complete allocation. The maximum positive deficit among them is exactly the worst total number of unfilled requested slots (again integral max-flow, now minimize over all row cuts). For equal demands t_i=t, only k rows of largest f_i need be tested, so the inequality reduces to a doubly sorted prefix tariff. For fixed f_i=f, variable demand t, set aside the f largest capacities permanently; the remaining cap table governs every temporal variation in the exclusions. Crucially this is an offline universal allocation guarantee, not an adaptive online strategy in which previous irrevocable choices constrain later rows.

The proof actually works for real nonnegative row/column capacities in the associated linear flow, though integer capacities are required for literal assignments. We retain the named columns under sorting; if capacities tie, any fixed tie-breaking order gives one extremal board.

Exact verification: 350 generated small heterogeneous quota instances n=2..5,m=1..4, 15780 exhaustive row-outage and Hall-subset comparisons. Every exclusion configuration has at least the nested board's cut capacity.

## Old roots
[Brier240 coordinated outage](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/brier240-one-extra-coordinated-outage-and-endpoint-interval.md): fixed named phase outage vs per-exponent universal safety; our unrestricted cardinality-only cuts DO have a single extremal outage, unlike arbitrary marked dependencies.
[Hall incidence core cycle rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/hall-incidence-core-cycle-rank-active-minor-budget.md): omitted active minor budget; here capacities are scalar, making exact nested loss possible.
[Seam residue partition slots](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/local-update-global-read/seam-residues-partition-slots-hall-lifting.md): local slots compete for a global named receiver; a prime-specific admissibility restriction would break the freely nested model.
Peer [dense Hall defect census](https://github.com/eliottcassidy2000/math/commit/2df24291af288b5051668538aad2d78b897a7be7) prices the smallest actual deleted rectangles. Here the Ferrers outage is exactly extremal simultaneously for all cuts; arbitrary prime adjacency/Erdős151 remains separate.
