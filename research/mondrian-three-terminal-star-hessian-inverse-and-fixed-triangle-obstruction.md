# Three seam terminals retain information a two-terminal edge forgets

The [two-terminal contraction](https://github.com/eliottcassidy2000/math/blob/98605a7e42b3aef5274a7a4c1dbc364f6494d2db/research/mondrian-two-terminal-module-schur-and-area-jacobian.md) keeps only total area. This fails at the very next terminal count: for a single interior seam, three named terminals recover every marked tile area from **one** boundary Hessian. The geometric reason is a boundary star-to-mesh map, as in [Dörfler–Bullo's Kron reduction](https://arxiv.org/abs/1102.2950), but with conductances determined by the equilibrium gaps. This is a local response identity for a specified seam network, not a search algorithm for seam graphs or a SAT reduction.

## A one-shot inverse

Let y_i be known boundary seam heights. Join each to one interior seam at x by a rectangle edge of positive area A_i. Its directed edge chooses the sign of y_i−x, and valid boundary data fix an open interval for x between designated lower and upper terminals. At the minimizer of −Σ_i A_i log|y_i−x|, put

    g_i = A_i/(y_i−x)^2,    G=Σ_i g_i.

The equilibrium equation is Σ_i g_i(y_i−x)=0. The linearized boundary-only Hessian is the Schur complement of the interior seam. For i≠j write c_ij=−H_ij; eliminating x from the star Laplacian gives c_ij=g_i g_j/G. Thus with at least three marked terminals one may choose two indices j,k different from i and each other, and recover

    q_i = sqrt(c_ij c_ik / c_jk) = g_i/sqrt(G),
    g_i = q_i Σ_j q_j,
    x = (Σ_i g_i y_i)/G,
    A_i = g_i (y_i−x)^2.

The last two formulas use only the heights and those recovered conductances, not any boundary-current readings, side lengths, or total-area input. Thus the reduced Hessian is already injective on positive star areas at a fixed valid height vector. A three-terminal reduced Hessian with strictly positive c_ij gives a valid positive star exactly when the reconstructed x lies in the prescribed interior interval; for unit-area up to a common scale, also test equality of the three reconstructed A_i. With more terminals, first verify the consistency equations c_ij=q_i q_j for every pair. If two terminals only are given, the elimination has just one conductance, (A_1+A_2)/(y_1−y_2)^2, so the separate marks are lost.

## A fixed weighted triangle cannot replace this star

Use three terminals at 0,t,1, A_1=A_2=A_3=1, and orient so 0<x<t<1, with one entering and two leaving edges. The stationary point is

    x(t)=(1+t−sqrt(1−t+t^2))/3.

This is the root in (0,t) of 3x^2−2(1+t)x+t=0; differentiating the energy gives the same balancing equation. At t=1/2 the interior seam height is (3−sqrt(3))/6. As t→1 from below, the center converges to 1/3 and all three g_i have finite, strictly positive limits. In particular c_(t,1) tends to 3/8: the limits of g_0,g_t,g_1 are 9,9/4,9/4. A direct weighted boundary edge joining t to 1 instead contributes fixed area a_(t,1) divided by (1−t)^2 to c_(t,1). A nonzero a_(t,1) would diverge, and zero would produce c_(t,1)=0 identically. The other edges do not enter this off-diagonal position. Thus no fixed weighted triangle on the three terminals matches the module for all these boundary settings. Since the two Hessians are analytic in 0<t<1, equality on an open subinterval would have implied equality everywhere. At a *single* setting the tangent triangle exists, with the state-dependent weights a_ij=c_ij(y_j−y_i)^2.

In other words, the two-terminal exterior really erases internal area labels, while the simplest three-terminal exterior can read them all in its differential response. This distinction is about named ports. It does not supply a Boolean choice on a fixed convex graph, integer realizability, or a global absolute-shtuka comparison. The archive's [marked path and jets](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-path-jet-comparison) distinction applies: a frozen first-order match is weaker than a chart valid while the ports move.
