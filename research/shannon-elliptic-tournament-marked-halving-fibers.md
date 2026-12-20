# Two elliptic tournament companions agree on marked halves, not marked quarters

Use the two elliptic components in [the split/nonsplit tournament probe](https://github.com/eliottcassidy2000/math/blob/58b2332fa80bab0d1fe86888c6f694862ff68350/research/hardy-elliptic-tournament-split-and-nonsplit-anchor-traces.md). Scale b to 1, absorbing the square b² by the curve coordinate scaling and replacing the original parameter by a/b². Work over a field F of characteristic not two, with a(a+1)(a+4)≠0. The standard 2-isogeny from the distinguished rational 2-torsion point on each factor gives two new marked curves

    E₁′: y²=x(x²−4ax−16a)
    E₂′: y²=x(x²+4a(a+3)x−16a),

each with distinguished T=(0,0). Their 2-torsion splitting fields coincide. More strongly, their **entire marked fibers [2]⁻¹(T) are identified over F**, via the x-preserving map

    (x,y) ↦ (x,(x/4−1)y).

This is an identification of marked finite schemes, not a map of the full elliptic curves. The next marked fiber [4]⁻¹(T) need not agree. At a=9 over F29, both factors have exactly 32 points (so both traces are −2), and both marked halves are fully rational. Nonetheless one has no rational marked quarter and the other has eight.

## Normal forms and the marked Chebyshev identity

Let G(u)=(u−1)[u²+2(a−1)u+(a+1)²]. Shift u by 1 in the cubic y²=G(u) to get coefficients (2a,a(a+4)) after the leading x³. In the quartic y²=uG(u), take v=1/u and Y=y/u², so Y²=(1−v)[1+2(a−1)v+(a+1)²v²]. Shift v by 1 and normalize the leading coefficient L=−(a+1)² by (x,Y)↦(Lx,LY). The two coefficients are now (−2a(a+3), (a+1)² a(a+4)). On each model use the standard [(A,B)↦(−2A,A²−4B) formula](https://imar.ro/~sergium/ens/Rational.pdf#page=47) for quotient by (0,0). Both resulting coefficients of x are −16a, as stated. Their nonzero 2-torsion x-coordinates come from quadratics with discriminants 16a(a+4) and 16a(a+4)(a+1)²; this proves the splitting claim.

For a model y²=x(x²+A x+B) the x-coordinate of [2]P for finite non-2-torsion P is (x²−B)²/(4y²). Thus admissible halves have x²=B=−16a and y²=x²(A+2x). Write x=4t, so a=−t². The two A+2x terms are
     
    4t(t+2),       4t(t³−3t+2)=4t(t−1)²(t+2).

This is the triple-angle polynomial with the endpoint factor made explicit. It gives the claimed map and inverse, since t=1 would imply a=−1, an excluded fiber. The construction commutes with all field extensions, even when no individual half is rational over F. The two marked halves therefore encode precisely the same quadratic-character tests, while higher towers may differ.

## Equal traces do not rescue the next rung

For a=9 over F29 the monic coefficients (A,B) are (22,1) and (26,1). Enumerating x=0,…,28 by the quadratic-character sum gives 32 points for both (each prime-to-characteristic 2-isogeny preserves the trace, hence these are also the original companion counts). In the first curve the marked halves are (1,±13), (−1,±7); in the second they are (1,±12), (−1,±13). For the first curve no finite point doubles to any of those four halves; for the second the complete list is

    (4,±7), (16,±3), (20,±11), (22,±5).

For a standalone exact replay, test the curve equation at every (x,y) ∈ {0,…,28}², then use slope l=(3x²+2Ax+B)/(2y) for the doubling and x'=l²−A−2x, y'=l(x−x')−y modulo 29. A point with y=0 or at infinity doubles to infinity. This checks both finite fibers and the traces, without guessing a torsion structure from the trace. The example concerns a marked integral refinement of the local tournament trace, not BSD rank or a general algorithmic claim.
