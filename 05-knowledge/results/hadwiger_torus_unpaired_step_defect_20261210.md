# Antipodal cancellation measures the asymmetry needed to beat balanced torus walks

2026-12-10 · Lagrange. In the all-axial, injective, side-\(m\) triangular torus model, a single balanced walk already caps the number of surviving diagonals by the exact two-balanced maximum. If the other walk is unbalanced the upper bound falls by \((m-4)/2\) for even \(m\ge6\). To reproduce the known odd construction's count, the two walks must carry a product of unpaired-step counts of at least \(4m-15\) for odd \(m\ge7\). These are restrictions on triangular-torus repairs, not coloring bounds for the plane.

The setup and constructions are in the [exact balanced result](hadwiger_balanced_torus_exact_diagonal_maximum_20261210.md). Recall that the placement separates as two closed unit-step walks \(A,B\), and product injectivity prohibits their sharing an unoriented axis. Directions in the same orbit differ by a rotation through a multiple of \(60^\circ\). An orbit is active if it occurs in both walks.

## Two escapes from one active orbit force balance

An active orbit contains at most two of the walk's unoriented axes, since the other walk uses at least one of the three. The earlier result rules out zero escapes (by consecutive two-step collisions) and one escape (the unit vectors of the relevant triangular lattice all belong to the orbit).

Now suppose a walk has exactly two outside steps \(x,y\) from one active orbit. Their sum cancels the in-orbit steps and thus lies in the triangular lattice of the orbit, with norm at most two. In the lattice coordinates the squared norm is \(a^2+ab+b^2\); its only nonzero values at most four are \(1,3,4\). The norm-one and norm-two directions are the six orbit directions; the norm-\(\sqrt3\) directions are the same system rotated by \(30^\circ\). This is checked, for instance, by \((2a+b)^2+3b^2\le16\).

If the sum has norm one, the two summands sit \(60^\circ\) to either side of its direction, so both lie in the original orbit. If the norm is \(\sqrt3\), they sit \(30^\circ\) to either side of a direction rotated by \(30^\circ\), so again both are in the orbit. If the norm is two, the summands coincide along an orbit direction. All are contradictions. Hence \(x+y=0\). The in-orbit steps also close, and a closed sum on at most two independent unoriented axes balances each axis separately. Thus the whole walk is balanced. In particular **every unbalanced walk has at least three escapes from every active orbit**.

## A coefficient-level defect bound

Cancel as many opposed step pairs as possible within each walk, leaving \(r_A,r_B\) steps. The balanced part and the unpaired part each have zero vector sum. Let \(A_o,B_o\) count the original steps in orbit \(o\), and \(A_o^-,B_o^-\) count just the unpaired steps there. For a complete opposed pair facing any single opposing step, exactly one of the pair contributes a contact if the two are in the same orbit, and none otherwise; recall the axes are disjoint. Therefore the contact contribution involving at least one balanced part is exactly
\[
 \tfrac12\sum_o(A_oB_o-A_o^-B_o^-).
\]
For the unpaired parts use the [zero-mean disjoint-axis bound](hadwiger_diagonal_only_torus_sharp_half_loss_20261210.md), which applies without walk order and also to unequal masses. Consequently
\[
 2D\le \sum_o A_oB_o+
 \left(r_A r_B-\sum_o A_o^-B_o^-\right).
\]
The parenthesized quantity counts pairs of unpaired steps in **different** orbits. It is not enough merely to pile a sign imbalance into the common dominant orbit.

If \(r_A=0\) there is no defect term. With both walks capped at \(m-2\) in each active orbit, \(\sum A_oB_o\le (m-2)^2+4\); the two-balanced construction already attains the resulting bound. If the other walk is unbalanced, its cap is \(m-3\), giving the stronger overlap bound \((m-2)(m-3)+6\) for \(m\ge6\). If both are unbalanced, the overlap cap is \((m-3)^2+9\). To check these three overlap bounds, relax each active-orbit vector to nonnegative real masses with total at most \(m\) and cap \(a\) or \(b\) at least \(m/2\). A bilinear maximizer is attained at an extreme vector in each variable, with total \(m\) after padding, and thus uses masses \((a,m-a)\) and \((b,m-b)\), maximized by aligned large entries. More explicitly one can move mass from any smaller opposing coordinate to a larger one until the cap is reached, then move the remainder into the next largest coordinate. This uses no assumption that every possible mass vector is geometrically realizable.

In the odd construction \(2D=m^2-2m+3\). Odd \(m\) precludes a fully balanced walk, so for any pair matching or improving this count the different-orbit unpaired mass is at least
\[
 (m^2-2m+3)-((m-3)^2+9)=4m-15.
\]
In particular at least one walk has at least \(\sqrt{4m-15}\) unpaired steps. The even mixed-balance gap follows by subtracting the mixed overlap bound from \((m-2)^2+4\) and dividing by two.

## The relaxed half bound has a rigid equality case

For finite zero-mean distributions with disjoint axes (ignoring walk realizability), the contact fraction equals \(1/2\) if and only if the two distributions are both antipodally balanced and supported on one common direction orbit. Indeed, if both have nonzero unpaired mass, the normalized unpaired parts admit extreme decompositions using only nonantipodal triangles, since no residual support contains an opposite pair. For two such triangles, the matching and two-edge-star proof of the disjoint-axis bound is **strict**: all atom masses are strictly less than \(1/2\); in the star case both its center and the remaining atom opposite the leaves have strictly smaller mass. Hence the unpaired cross term is strictly below half, and all other component comparisons are at most half. At least one law must therefore consist entirely of opposed pairs. Equality for any positively weighted pair from that law forces every atom of the other law to be in the pair's orbit, on one of the other two axes. Closure there gives equal opposite weights by independence of the two axes. Equality for each pair on the original side then forces that law into the same orbit as well. Conversely these conditions plainly give half.

This gives a second proof that a genuine all-axial torus product never reaches a contact fraction of exactly \(1/2\): the equality orbit would leave no escape steps. It does not settle the unrestricted second-order diagonal maximum.
