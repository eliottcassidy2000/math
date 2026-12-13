# Zero drivers: the sharp small-width clock and a hidden period 16

Use the [integer neutral-run compression](https://github.com/eliottcassidy2000/math/commit/8ec39b25c9d509793866bd520330cb27512ea6a0), [binary Pascal clock](https://github.com/eliottcassidy2000/math/commit/27122652d0329f3eefaabfe135035b8915b92f1f), and [full cap-two inverse](https://github.com/eliottcassidy2000/math/commit/14cde3f65cd176d4515efad9c869fddb61d84dd9). Take r integer heights with an identically zero right boundary; the strip map is T(x)_i=|x_i−x_(i+1)|, using x_r=0. A shorter equivalent run must leave the *whole* strip state unchanged, not just its parity.

## At cap two the exact worst representative is r−1+P−1

Let P be the least power of two at least r. If the top row has no 1 it is twice a binary Pascal strip. Otherwise let j be its rightmost initial 1. The part to the right stays twice binary, and column j stays at 1 forever (its neighbor is 0 or 2). By time j each cell to its left has a top interval containing the marked 1, so can no longer have height 2, by the cap-two guard. From that time it is a binary strip with boundary one. Its exact period divides P, as does the twice-binary part. Thus every orbit enters its cycle by row r−1, with period dividing P.

Both bounds hold at equality in a single example for r≥2, namely (2,0,…,0,1). The leftmost height stays 2 through row r−2, because its cone has not met the 1; it never returns to 2 after that. Its eventual parity period is exactly P: view the full binary vector as a rightmost unit basis vector, whose successive spatial shifts have rank r, or use the constant-one marked boundary clock. Thus the orbit has r−1 transient states followed by P distinct cyclic states. The last of these first occurs at r−1+P−1, proving sharpness. The formula also gives 0 for r=1.

## Width four cannot double its four-cycle, at any cap

For r≤3 the isometric fold lemma gives periods dividing 1,2,4 respectively. At r=4 it remains to rule out a doubling of a period-four suffix. Read the rightmost column as constant a. The next is eventually a two-phase driver with heights A≥B, A+B=a (choose time origin to put A first). If its left neighbor has period four, the at-two-tick map F_B F_A exchanges two distinct values. Each fold must act isometrically on their interval because distance returns after the second block. The negative-slope branches of F_B F_A are [0,A−B] and [A,A+B]. The second maps into [0,B] and cannot carry a nontrivial invariant interval. Hence the exchanged values u,u′ lie in the first branch with u+u′=A−B. Their full four-phase driver for the fourth column is (u,u′+B,u′,u+B).

A doubling would give a nontrivial two-cycle of the four-fold return map on the outermost column. Its interval is reflected, so the midpoint follows a closed itinerary with an odd number of negative signs. At each fold the midpoint height must be strictly positive, because the entire positive-length interval is mapped isometrically into nonnegative heights. For signs σ_i (the sign of midpoint minus driver), solve m_(i+1)=σ_i(m_i−y_i) with m₄=m₀. The eight negative-product sign words have the following forced nonpositive entry:

| signs | forced midpoint entry |
|---|---|
| −+++ | m₀=−u′−B |
| +−++ | m₀=0 |
| ++−+ | m₂=−u−B |
| −−−+ | m₀=−B |
| +++− | m₂=0 |
| −−+− | m₁=0 |
| −+−− | m₂=−B |
| +−−− | m₃=0 |

Thus width four has period dividing 4 and width five period dividing 8, all caps. The simple binary examples attain those upper bounds.

## Width six really has a parity-invisible longer phase

At cap 8 the state (0,2,7,0,0,8) is on a 16-cycle. The right five columns repeat in 8 ticks, while the first entry changes from 0 to 2 and returns in the next 8. Its actual first column is
\[
 0,2,3,1,4,0,3,1,\quad 2,0,5,3,2,2,1,3 .
\]
The parity of the **whole** strip has period 4 (the only odd initial entry is 7 with two sites to its left). Thus the binary period rule cannot bound the integer clock. This is the first such width: the all-cap argument above excludes any period beyond the full-width binary bound for r≤5. Exhaustion at width 6 shows that cap 7 still gives maximum 8, and that at cap 8 the displayed 16-cycle is unique up to phase.

There is a separate substantial sharpening for the capped search mentioned in the neutral-run note: at width 4 and cap 5, the exact longest first-visit index across all zero-run orbits is **12**, not the upper bound 42. Its maximum preperiod is 9 and period at most 4. The initial vector (2,5,0,1) attains both (its cycle begins at (1,1,1,1) at row 9). This prices neutral elapsed time only and does not assume that actual prime-gaps give a zero boundary.

**Finite replay:** enumerate integer states in base H+1, make one successor by simultaneous adjacent absolute differences, and walk each unclassified state until it meets a previously classified state or repeats a current one. On a cycle mark the cycle length and transient zero. On its incoming directed path propagate length and increment transient by one. The maximal first-visit index over starting states is max(transient+period−1). At (r,H)=(4,5) the cycle counts at periods 1/2/4 are 9/21/57. At (6,7) the counts at 1/2/4/8 are 12/48/330/459; at (6,8) at 1/2/4/8/16 they are 16/96/606/659/1. The width-six cap-7 maximum also bounds all smaller caps by inclusion.
