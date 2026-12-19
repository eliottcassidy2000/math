# Exact depth–spread frontier for one heavy flag and unit flags

Extend [Euler's linear-depth obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1ebb42106220260ae4cdf1391dba9351723e845f/research/euler-filtration-balanced-bracket-forces-linear-depth.md). Use distinct marked lines in a plane, one flag of gap M and m unit-gap flags, with M≥m. Allowed bracket height H is in edges and m+1≤2^H. The heavy flag can be fixed first (or last), or the leaves can be freely reordered. Then the minimum final gap is exactly M−r, where r is the largest nonnegative integer with

    r ≤ min(m,H,2^H−m),        r ≡ m mod 2.

This also gives a lower bound if the heavy flag is required at a particular interior position; attainment there is not asserted.

In a unit subtree the spread is its size modulo 2, because absolute subtraction preserves parity and the only possible spreads are 0 and 1. Along the heavy path the current spread is the initial M minus the number of odd siblings so far: the value is positive before each nontrivial subtraction, so the heavy mark never switches until a possible final zero. Every sibling's named positive line belongs to its own disjoint set of leaves. Thus even in an integral flag formulation the distinctness condition is sufficient for absolute subtraction.

If the heavy path has length k, its sibling capacities from root downward are 2^(H−1), …, 2^(H−k). The tree uses at most 2^H−1 sibling slots. Every odd sibling wastes at least one slot relative to its even capacity, except possibly the last capacity-one sibling. So m+r≤2^H and r≤H,m. The parity condition follows by summing the sibling sizes.

If m≤H, attach all m light leaves singly. Otherwise use a heavy path of length H, so the sibling capacities are 2^(H−1), …, 1. The last sibling is odd. Choose any r−1 other siblings to be odd. At those siblings permissible sizes form a step-two interval from 1 to capacity−1. At even siblings they range from 2 to capacity in steps of two. Together with the final singleton, the attainable total sizes are the step-two interval

    [2H−r, 2^H−r].

Here r≥1. For m>H, the proposed r belongs to this range of feasibility: if the height bound determines r then r is H or H−1 and m+r≥2H. Otherwise r=2^H−m (already the right parity), and 2^H≥2H. Each chosen sibling size can be realized by an ordered full binary tree within its own height budget, by recursively splitting its leaf count across the two child capacities. Orient all siblings on one side of the heavy path to keep the heavy leaf at the endpoint of the fixed order.

The full dyadic board has m=2^H−1, so it can spend only one unit of heavy spread even though there are H levels. For H=5, at m=31 the sharp residual is M−1, but at m=27 it is M−5. The spare-slot constraint is separate from the linear depth needed for exact balance. This is a weighted-bracket result, not a statement about arithmetic descent.

Replay: enumerate all 82,500 ordered full binary trees through 12 leaves with heavy leaf first, recording height and the odd-sibling count. All 57 feasible tested pairs of size and height cap match the formula.
