# Rotating sign carriers realize the graphic matroid of joint alignments

2026-12-12. Extends [the frustrated triangle](https://github.com/eliottcassidy2000/math/commit/ec84841f06c329d864a4124b826ad15b03120360) and gives an explicit construction for [the phase-Gram variational dictionary](https://github.com/eliottcassidy2000/math/commit/8bbb89e7ecf957a00d069b105dc021a55e7c5154).

**Theorem.** For every fixed finite simple graph G on k vertices there is gamma_0>0 such that, for 0<gamma<gamma_0, one can realize the following by polylogarithmically varying signed carriers. The edges of G, and only those edges, have positive limiting maximum pair overlap gamma. A set of edges can attain its positive maxima simultaneously iff it is a forest. At every phase assignment the order-one correlations are supported on a forest; at a suitable assignment every spanning forest attains its positive envelope exactly in the limit.

Take independently biased roots with fixed bias b>1/sqrt(2) around those carriers, and the central cap threshold A~2sqrt(m log m). For typical roots the common-target exponent is exactly

    theta(b) min_{F spanning forest of G} 1^T (I+gamma A_F)^(-1) 1,

where theta(b)=(2-sqrt(2(1-b^2)))^2/(2b^2) and A_F is the adjacency matrix. The theorem concerns one test word hitting all roots, not coverage by an entire random bank.

## Construction and cycle criterion

At each vertex i, reserve one length-gamma window starting at u_(i,e) for every incident edge e. Choose the start points in (0,1) generically, then take gamma small enough to keep the windows disjoint at every vertex. An edge has a private square wave at an assigned polylogarithmic frequency, reused only by the two endpoint windows, with the same waveform measured from its window start. Fill all unused space at a vertex with another private frequency, and extend antiperiodically. Use frequency scales with diverging successive ratios (at least log^4 m); all the mismatch correlations tend to zero uniformly in phases by cutting into the slower waveform's intervals and summing the faster one. Thus only overlap of the two same-edge windows can give an order-one correlation, of modulus at most gamma.

For an oriented edge i->j write g_ij=u_(i,e)-u_(j,e) modulo 1. For every simple cycle, the signed cyclic sum of the g_ij can and will be chosen nonzero. The bad choices are a finite collection of proper affine constraints modulo integers on the start points. Let epsilon_0 be the least distance of these sums to an integer. Further shrink gamma so that k gamma<epsilon_0. If an edge's windows overlap, relative phase is within gamma of its g_ij modulo 1. Adding around a cycle shows that a simultaneous overlapping cycle is impossible. Conversely for any forest solve the edge phase equations by assigning one free root phase in each component and propagating it. Choose the two-sheet sign when traversing each forest edge to give positive overlap. For a spanning forest, every unselected graph edge joins vertices already linked by a forest path; it cannot overlap, since then there is a cycle. This proves the claimed edge-set criterion, including the absence of unintended seams.

## Optimizing the marked Gram price

Choose gamma small enough that gamma times the maximum degree is <1/2. For every forest F, put G_F=I+gamma A_F. Its precision vector x_F=G_F^(-1)1 satisfies 0<x_F<=1 entrywise: the Neumann bound gives ||x_F-1||_infinity <=gamma Delta/(1-gamma Delta)<1, then x_F=1-gamma A_F x_F gives the upper bound. At any alignment its Gram is bounded *entrywise above* by G_F for some spanning forest F (extend the active forest). Positive multiples of x_F are admissible common carrier tilts. With Y=(2-sqrt(2(1-b^2)))/b, the residual clipped cost supports the slope -Y x_F at the threshold Y, because every entry is at most one and the left residual slope magnitude is at least Y. Thus the joint variational cost at that alignment is at least (Y^2/2) 1^TG_F^(-1)1. Equivalently one can use exponential Markov with test vector Y x_F plus the clipped residual inequality from the triangle proof; the polylog grid controls all alignments at once.

At the exact alignment for a minimizing forest the Gram tends to G_F. Tilt by (Y+epsilon)x_F; all carrier coordinates are then above their thresholds. The same early-phase relative two-cap estimate (or the general variational theorem) gives hits in all fixed k roots with high tilted probability. Undoing the tilt gives the matching exponent.

**One missing cut on a cycle.** For a k-cycle any spanning forest is a path P_k. Its inverse price is explicit: if z=(-1+sqrt(1-4gamma^2))/(2gamma), then

    1^T(I+gamma A_(P_k))^(-1)1
      = [k - 2 z(1-z^k)/((1-z)(1+z^(k+1)))]/(1+2gamma).

Indeed the solution at position i is [1-(z^i+z^(k+1-i))/(1+z^(k+1))]/(1+2gamma); it solves the three-term recurrence with zero endpoint values at i=0,k+1. The corresponding fully coherent cycle would cost only k/(1+2gamma). The positive difference is an exact cut price for a cycle whose edgewise transports each look optimal but do not close; in particular this distinguishes a square from a hexagon by more than just total degree.

Archive draws: [graph gain classifiers](https://github.com/eliottcassidy2000/math/commit/24d5eb4693b61bf6ef1d96f838d6df72698ba35e) for assigning pair transport before testing cycles; [pair-orbit holonomy](https://github.com/eliottcassidy2000/math/commit/c5b4e6a98edbbb008062ca57789b4d8b69e0f2f0) for the cycle test rather than pair scores; [odd-cycle ribbon state model](https://github.com/eliottcassidy2000/math/commit/844706ab1cd3e8372a5010ead563390a55600d16) for the path recurrence after a cut. This is an exact model of marked compatibility; it does not construct arithmetic geometry over Spec Z.
