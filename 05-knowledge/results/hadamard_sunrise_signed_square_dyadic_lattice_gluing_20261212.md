# Two stable lattices and one reversed gluing recover the dyadic signed-square order

Continue the [integral signed-square order](hadamard_sunrise_signed_square_integral_order_idempotent_exchange_20261212.md). Let R=Z₂[I,A,B,AB] with A=[[0,−2],[1,0]], B=[[1,2],[1,−1]]. Its only stable lattice classes up to homothety are L₀=(e₁,e₂) and L₁=(2e₁,e₂). Keeping both lattices recovers an order I larger by index four. The missing condition is an explicit reversed comparison of their mod-2 reductions.

In the indicated bases a map M=[[a,2b],[c,d]]∈I reduces to M₀=[[a,0],[c,d]] and M₁=[[a,b],[0,d]]. If J swaps the two coordinate labels, **R={M∈I : M₁=JM₀J}**, because the equation imposes a=d and b=c mod 2, exactly the two intrinsic order conditions. At 3 its Iwahori order already follows from the adjacent lattice pair, with no such extra comparison.

The only R-invariant line in L₀/2L₀ is span(e₂), because A is a nonzero nilpotent there; it yields L₁. In the L₁ basis A is [[0,−1],[2,0]], whose only invariant line mod 2 is the first one; the resulting neighbor is 2L₀. If a further stable class, normalized inside L₀, had elementary divisors (0,n), then L+2^i L₀ would give stable intermediate classes of distances i for 0≤i≤n. This proves there are exactly two classes.

Abstractly R/2R=F₂[x,y]/(x²,y²) with x=A, y=B−1. In the linked lattice reductions y and x have equal images. The kernel is the two-dimensional square-zero ideal (x+y), with basis x+y and xy, or integrally 2I/2R. Thus the linked first-digit representations determine the integral gluing *condition on ambient maps*, but do not faithfully represent the intrinsic reduced order. An unmarked list of stable lattices, even complete, cannot encode this signed square.
