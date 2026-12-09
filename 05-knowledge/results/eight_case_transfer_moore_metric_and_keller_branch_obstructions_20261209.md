# Eight cases, two exact transfer obstructions

Write \(M\) for the existence of a degree-57 diameter-two Moore graph, \(K\in\{6,7\}\) for the plane chromatic number, and \(J\) for the complex planar Jacobian conjecture. For the 6–7 framing see [the no-five-color proof and classical upper bound](https://github.com/openai/math/tree/main/preprints/The-Euclidean-plane-is-not-five-colorable-September-23-2026). These are eight logical cases; this argument does not establish their independence or assert that all eight can occur.

| \(M\) | \(K\) | \(J\) | consequences relevant to the attempted transfer |
|---|---|---|---|
| yes | 6 | true | at most 2400 induced Moore sites in a planar unit-distance realization; at least 4605 lost contacts on the full placement; one polynomial parity-layer model ruled out |
| yes | 6 | false | same metric bounds; a Keller counterexample is not a Collatz orbit |
| yes | 7 | true | at most 2799 induced Moore sites in a planar unit-distance realization; at least 2090 lost contacts on the full placement; parity-layer model ruled out |
| yes | 7 | false | same metric bounds; a 7-chromatic unit-distance witness and a Keller counterexample do not encode a divergent orbit |
| no | 6 | true | no full Moore board to use; parity-layer model ruled out |
| no | 6 | false | no full Moore board to use; false Jacobian does not supply a marked arithmetic orbit |
| no | 7 | true | a finite 7-chromatic unit-distance witness is the available replacement, but needs a new transfer lemma; parity-layer model ruled out |
| no | 7 | false | both kinds of counter-witness can be finite; a shared repeated arithmetic address is still missing |

The 7-chromatic finite witness assertion uses the de Bruijn–Erdős compactness theorem for finite color palettes. It is not a claim that the witness is contained in a hypothetical Moore graph. The table lists the consequences of the two transfer arguments below, not all consequences of each hypothesis.

## The Moore–plane interface: at least 2090 contacts must disappear

A hypothetical [degree-57 Moore graph](https://doi.org/10.3390/axioms15050332) has \(N=3250\) sites, adjacency \(A\), and \(\lambda_{\min}=-8\). From \(A^2+A-56I=J_N\) and connected regularity, the two nonprincipal possibilities are \(7,-8\). For the indicator \(v\) of a color class of size \(s\), decomposition into its constant component and orthogonal component gives
\[
v^\top A v\ \ge\ \frac{65}{3250}s^2-8s .
\]
In a planar placement of all \(N\) sites, pull back any \(K\)-coloring of the unit-distance plane. A monochromatic Moore edge must have lost its required unit distance. Thus by Cauchy–Schwarz,
\[
E_{\rm lost}\ge E_{\rm mono}\ge \frac{3250}{2}(65/K-8).
\]
Round up to 4605 or 2090. In particular the whole graph cannot be a planar unit-distance graph in either chromatic branch (also immediate from Hoffman giving \(\chi\ge9\)). For a subset of \(m\) sites preserving every induced Moore edge as unit length, each color class is independent and has size at most 400, so \(m\le400K\).

**A strict bound at seven colors.** Saturation at \(m=2800\) would force all seven classes to have exactly 400 vertices for *every* plane 7-coloring. In a regular hexagon coloring of side length \(s\), choose a triangular center lattice of nearest distance \(\sqrt3 s\). Its sublattice generated in 60-degree coordinates by \((2,1),(-1,3)\) has index seven and shortest nonzero distance \(\sqrt{21}s\). Color by its cosets. Any \(1/(\sqrt{21}-2)<s<1/2\) gives proper coloring: a hexagon has diameter \(2s<1\), while distinct same-color hexagons have separation at least \((\sqrt{21}-2)s>1\). Boundary assignment to any incident tile is allowed. Rotate generically and translate the coloring so that one point crosses the relative interior of a tile edge transversally with none of the other finitely many points on any tile boundary at that instant. Such a position exists: for a chosen edge direction, avoid the countably many rotations where the displaced position of another point could line up with a parallel translated edge, and then avoid the discrete intersections with nonparallel edges along the chosen edge. Neighboring hexagons have different cosets. On the two sides of the crossing, exactly one point changes color, contradicting seven equal class sizes. Thus \(m\le2799\), even if the exact chromatic number is unknown. This is not a stronger lower bound on the plane chromatic number.

There is also a nonmetric equality test. If seven disjoint 400-cocliques existed abstractly in the Moore graph, equality in the spectral bound makes every outside vertex have eight neighbors in each one. The remaining 450 sites would form a perfect matching, since 57 minus \(7\cdot8\) is 1. The 2800 colored vertices would define a group-divisible design on 225 pairs: their blocks are the nine remaining neighbors, a block meets a pair in at most one point, and every pair of points *from different matched pairs* lies in exactly one block by the Moore common-neighbor law. This is a constraint on such a decomposition, not an existence or nonexistence proof.

## Two parity-layer rigidity tests

Work with the two shortcut Collatz branches. The previous [unimodular landing chart](https://github.com/eliottcassidy2000/math/blob/6c958b7f594a1a620e8cfe847bfe8b223b8e5048/05-knowledge/results/collatz_unimodular_landing_chart_and_stabilized_height_20261209.md) makes each separately invertible.

First, assume the planar Jacobian conjecture (standard formulation as in [Bass–Connell–Wright](https://doi.org/10.1090/S0273-0979-1982-15004-9)). There cannot exist one polynomial Keller map \(F=(P,Q)\) implementing the two different affine \(x\)-slopes on horizontal input parity lines \(y=0,1\), with each sent into a horizontal output line. Indeed \(F\) would be an automorphism. The fiber of \(Q\) containing the first line must then equal that line; \(Q-Q(x,0)\) is an irreducible defining polynomial of that fiber, hence is a nonzero scalar multiple of \(y\). Constant Jacobian forces \(P_x\) constant across both layers. This contradicts the slopes \(1/2,3/2\). The same restriction holds if the equations are imposed solely on the infinite appropriate parity progression in each line, by polynomial identity there. Thus constructing that precise Keller encoding would *refute* \(J\), not translate a proof of \(J\) into Collatz convergence. This does not rule out very different nonlinear encodings.

Second, without assuming \(J\), use the two natural separate Keller maps
\[
F_0(x,z)=(x/2,2z),\qquad F_1(x,z)=((3x+1)/2,(2/3)z).
\]
Their Jacobians are 1. Any polynomial conserved by \(F_0\) is \(p(xz)\), as each monomial \(x^a z^b\) gets the factor \(2^{b-a}\). But \(F_1\) sends \(xz\) to \(xz+z/3\), so no nonconstant polynomial is conserved by both. The same obstruction holds if invariance is asserted only for the correct parity progression of \(x\) and all positive real \(z\): it is a polynomial identity by vanishing on that product set. Local Jacobian-one charts therefore do not produce even a common polynomial invariant in this straightforward lift, much less a coercive stopping function. This does not rule out inequalities or more elaborate invariants using the same stabilized address at subsequent scales.

## The targets that remain

**Chan–Pak.** The [existing strong-component reduction](https://github.com/eliottcassidy2000/math/blob/3978b575b725326ba10c49564382616fd1d8cb00/05-knowledge/results/chanpak_strong_orders_odd_moore_packing_20261209.md) and the 49, 63, 343 seeds reduce the missing realization task to \(p,7p\) for primes \(p\ge5,\ p\ne7\). Each such target, if attained, has one nontrivial strong component, since strong-component concatenation multiplies path counts and 7 itself is unavailable. [Busch's bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) bounds that component by \(1+3\log_5 H\) vertices at target \(H\). So a transfer has a concrete finite target at each height. A finite palette of witness tournaments combined only by ordered join cannot cover all those primes: its path counts have a fixed finite prime support. The seven-color obstruction or a hypothetical single Moore board does not supply the needed growing family.

**Collatz.** By the [previous equivalence](https://github.com/eliottcassidy2000/math/blob/f56106e92f96f5fb0c782b5b8b53eaebd5266512/05-knowledge/results/collatz_zero_padded_address_and_two_staircase_comparison_20261209.md), excluding divergence is exactly excluding a positive stabilized input whose logarithmic coefficient never crosses below zero, from its marked minimum. A finite-color graph witness or failure of an unmarked polynomial chart does not establish that pointwise exclusion; and nontrivial Collatz cycles are a separate target. None of the eight cases has yet been shown here to imply either conjecture. The quantified contact loss and rigidity proofs say which direct interfaces cannot support such an implication.
