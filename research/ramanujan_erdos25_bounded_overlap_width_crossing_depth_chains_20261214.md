# Erdős 25: bounded overlap width allows crossing prime-power depths

**Theorem.** Fix an initial finite core of primes and a bound \(d\) on the number of distinct outside primes in each delayed congruence row. For each nonempty finite set \(I\) of outside primes contained in at least two **distinct outside supports**, look at the exponent vectors on \(I\) of rows containing \(I\). Assume these vectors have uniformly bounded antichain width \(K\) in coordinatewise order. At every prime that belongs to the initial core or occurs in two distinct outside supports, assume that the union of the labeled local balls of depth greater than \(J\) has Haar mass tending to zero as \(J\to\infty\). Then the survivor set has natural density equal to its unactivated Haar mass, for arbitrary finite delays \(T_m\ge m\).

Exponents at primes private to one support are completely unrestricted, with **no** address-tail hypothesis on those primes. Shared exponent vectors can be incomparable and the actual boxes can cross. For example, on two overlapping primes one may have all depth vectors \((j,j+1),(j+1,j)\), with labels lying in fixed finite sets of persistent local addresses; the two vectors at each step are incomparable, but there is a cover by two chains. This strictly extends the [one synchronized chain result](https://github.com/eliottcassidy2000/math/blob/d0859792d71659d78c0d911879ac7bb2acaf442f/research/erdos25_synchronized_unbounded_precision_addressed_tails_20261214.md). It also contains the [finite shared-exponent menu theorem](https://github.com/eliottcassidy2000/math/blob/772b42062cc1996a559230527d0226adcde82408/research/ramanujan_erdos25_bounded_rank_finite_shared_exponent_menus_20261214.md), since such menus give width at most \(K_0^d\) and vanishing tails on shared primes. Unrestricted [Erdős #25](https://www.erdosproblems.com/25) remains open.

## A crossing is charged by the two marginal chain energies

First truncate the initial core, using the addressed-tail edit of the synchronized result: retain maximal local balls in each omitted tail; their weights sum to the tail mass, and an actual activated hit through \(X\) can be in such a ball only when its modulus is \(\le X\). Arithmetic upper-density cost is therefore at most twice the Haar tail cost. Work in a fixed core stratum for now.

For each shared set \(I\) as above, cover its depth vectors by \(K\) chains and assign each vector to one chain. Finite Dilworth followed by compactness of finite colorings gives this also for the countable family. Within a chain, the boxes at its depths form nested tree partitions, but **between chains no ordering is assumed**. Pack row masses \(0\le x_e\le w_e\) under the ancestor-box capacities on each \((I,\text{chain})\) tree, counting only rows assigned to that chain on \(I\). The Haar load on \(I\) for one chain is
\[
 V_{I,c}=\sum_{e:\ \text{assigned to }c\text{ on }I}
             (x_e/\mu_I(A_e|_I))\,1_{A_e|_I}.
\]
For two compatible projections within this chain one contains the other. Sum the product in the \(L^2\) norm by charging the inner projected box to the capacity of the outer one. This gives
\[
 \|V_{I,c}\|_2^2\le 2\sum_{e:\ \text{assigned to }c\text{ on }I}x_e .
\]
Now apply Cauchy–Schwarz **before** attempting to orient a crossing:
\[
 \Big\|\sum_c V_{I,c}\Big\|_2^2
 \le K\sum_c\|V_{I,c}\|_2^2
 \le 2K\sum_{e:\ I\subseteq S_e}x_e .
\]
If two distinct supports meet in exactly \(I\), their joint contribution is the integral of the product of their normalized projected loads on \(I\), as the other coordinates are independent. Sum all these pairs by the displayed bound, overcounting safely with nonnegative weights. Each row is charged on at most \(2^d-1\) such subsets. Disjoint supports have zero covariance. For each identical support use the [exponent convolution](https://github.com/eliottcassidy2000/math/blob/772b42062cc1996a559230527d0226adcde82408/research/ramanujan_erdos25_bounded_rank_finite_shared_exponent_menus_20261214.md), which allows arbitrary powers with a bounded constant at fixed rank, and takes care of every private coordinate. Thus the weighted hit count has variance \(O_{B,d,K}(\sum x_e)\).

## What the dual cover is allowed to buy

An unbounded packing gives avoidance density zero by finite-prefix Chebyshev. Otherwise a bounded-cost global dual is obtained by compactness: each row has finitely many ancestors in each of its assigned chains (all component depths are bounded by the row's depth vector). Choose the first balls where the cumulative charge on their tree reaches \(2^{-d}\), and individual rows whose charge reaches that threshold. For each tree the first balls are disjoint and their mass is bounded by \(2^d\) times its integrated charge. The selected boxes and rows thus have summable mass and cover every original row.

For each finite prefix of the cover, keep **only constituent original rows**, not the projected boxes as hits. Move the primes of its retained boxes to the core, reducing the outside rank by one or more. Every newly moved prime was shared in the old family, so its address-tail assumption makes its enlarged-core truncation legitimate. Restriction to a subfamily cannot increase width, and if a prime is shared after removing core coordinates it was already shared before removal. The induction therefore needs no new tail hypothesis on a previously private prime. Finite individually retained rows can be imposed without moving their private primes into the core, by approximating the lower-rank subsystem by its finite original prefixes, as in the shared-menu proof. The tails of the bought boxes are harmless in arithmetic as well as Haar: a containing box has modulus dividing an active original modulus, so its arithmetic cost through \(X\) is at most \(2X\) times its mass. Let the finite covers exhaust the summable list, then remove the original core truncation. Rank zero is periodic after arbitrarily small core-tail edits.

**Structural payoff.** A mixed nesting pair need not be assigned a false dominance direction. Its cost is the inner product of two actual marginal load functions; the tree is used only to control the energy of each of those functions separately. Keeping the exact row identity through the dual remains essential.
