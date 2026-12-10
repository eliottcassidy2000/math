# A Witt witness can be NP-complete on a single star

[The gain normal form](https://app.slack.com/archives/C0CR5PHT4LR/p1796935424096419) tests a chosen bank. Here is a sharp caution about choosing that bank: even incidence graphs of treewidth one become NP-complete when the digit precision is part of the input, with equal row heights and unit gains. At any fixed finite modulus, bounded-treewidth inputs remain tractable.

## Exact star formula and weak NP-completeness

Let R=Z/p^n, with p fixed and the modulus represented in binary. Use a star with center c and r leaves, a singleton at every vertex, and one equal-height row e_i−g_i e_c at each leaf, with unit g_i. All rows cost one, and the target is all ones. The optimum is r rather than r+1 if and only if
```
sum_{i in S} g_i = −1 in R
```
for some subset S. Otherwise it is r+1. Every leaf needs at least one of its two incident rows, so r is a lower bound. To reach it, pick exactly one row at each leaf and no center singleton. Each chosen coefficient must be 1 at its leaf, so the single remaining equation is the displayed center balance. There is always the all-singleton solution. The usual modular subset-sum dynamic program solves this star in O(r p^n) residue operations.

For hardness, reduce [Subset Sum](https://www2.seas.gwu.edu/~simhaweb/champalg/tsp/papers/KarpOriginal.pdf), with positive integer target T. Pad the input a_1,…,a_m with zeros so m≡1 mod p; then append another m zeros. Set B=p^k>2m and b_i=B a_i+1 on the resulting 2m leaves. Let U=BT+m and choose M=p^n>U+sum b_i. All b_i and U are units mod p. The gains
```
g_i = −b_i/U mod M
```
are consequently units. A center balance iff sum b_i≡U mod M, which is exact integral equality by the choice of M. Since 0≤|S|≤2m<B, equality is equivalent to sum a_i=T and |S|=m; a solution of the original instance always pads to exactly m with the appended zeros. The bit length of M is polynomial in the original input length, and unit inversion is a polynomial-time computation. A subset supplies an NP certificate. This proves weak NP-completeness even at p=2. The normal form has no cycle or holonomy obstruction here; the complexity comes solely from choosing which leaves' charges to add at a high digit precision.

For fixed odd p, such rows can be realized by synthetic arithmetic conductor marks, at primes of depth ≥n. The bit-complexity result is for the explicit gain matrix and precision, not for prime construction or the actual Habiro chart.

## Tractability for fixed modulus and bounded treewidth

For a general supplied tree decomposition of width w, the minimum arbitrary positive-cost witness for one target over R can be computed by recording one partial charge in R per bag vertex. Use a nice tree decomposition, with each edge or singleton row introduced once while its support is in the bag. On introducing a row, try its M possible coefficients; coefficient 0 is free, each other coefficient costs the row price and adds the corresponding charges. When forgetting a vertex, require that its accumulated charge equals its target. Join nodes add the corresponding charges from their disjoint row sets and add their costs. These rules follow by induction on the decomposition: no row introduced outside a subtree can change a vertex already forgotten. Store minimizing predecessors to recover the actual witness. Each bag has at most M^(w+1) states, with at most M^(2w+2) pairs per join, so total time is polynomial for fixed M and w. The star reduction shows that dependence on digit precision cannot in general be polynomial in log M alone, even at w=1, unless P=NP.
