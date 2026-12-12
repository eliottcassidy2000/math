# A universal apex-mean bank preserves the entire expected slot vector

The [56/36 bank criterion](hadamard_shortest_fair_apex_banks_fibonacci_wings_20261212.md) is not limited to a Hamilton read or to a transitive core. For every tournament T, let p_j(T) count **unlabeled** collections of j nonempty directed paths partitioning the vertices, and F_T(q)=Σ p_j(T)(q)_j. For an attached apex, the entire vector p_j(T+x) is a multilinear polynomial of degree at most two in its contacts (each path containing the new vertex uses at most two of them). In signed coordinates its linear coefficient sum is zero: the two constant masks give the same slot polynomial qF_T(q), since a universal source or sink is an ordinal singleton and a directed path occupies one slot. This can also be seen by appending or prepending it inside the chosen slot, including an empty slot.

Consequently **equal signed first moments and zero pair products are sufficient for the full expected vector**, even at nonzero common bias. They are necessary for a universal bank over all cores on n≥4, since its first entry is the universal Hamilton mean and the prior rectangle proof applies. Thus the shortest banks for the universal full expected vector at sizes 55,34 are unchanged: 56 and 36. The biased Hadamard-bank variants keep the full expected vector too.

Explicitly, under either truly fair contacts or any such bank, one random step has the linear action

    E[p'_j | T] = p_(j−1)(T) + j p_j(T) + j(j+1) p_(j+1)(T)/4.

The first summand uses an apex singleton, the second extends either end of one existing path, and the last selects an ordered pair of paths and joins them through the apex. Missing terms are zero. This is a uniform identity on all cores, so it can be iterated: choose at each size any universal exact bank, even one with conditional choice of the bank given the current board. The expected path-cover vector after any finite number of additions matches the fair process exactly. No claim follows about the variance, an individual attachment, or a fixed small bank when the core changes and the universal moment conditions fail.

This separates two meanings of “repeatable”: the linear *mean* interface closes exactly on the slot vector, while the named physical state still needs the directed endpoint pairs or higher boundary data from the earlier notes.
