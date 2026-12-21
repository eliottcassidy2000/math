# Reading tournament symmetries as glued cyclic diagrams

A000568 counts tournaments up to vertex relabeling. This note gives a structural reading of each symmetry contribution, not a claim that the final integer takes no arithmetic work.

## The all-orders rule

Cut a relabeling into rotating vertex loops. If one loop has even length a, its half-turn swaps opposite vertices, so no tournament is fixed. Otherwise every unordered edge orbit permits one independent oriented bit: no odd-order group element can interchange two vertices.

* A loop of odd length a has (a-1)/2 internal edge tracks, one per cyclic distance up to sign.
* Two named loops of lengths a,b have gcd(a,b) shared tracks. Their phase difference modulo gcd(a,b) is a complete invariant for the simultaneous one-step clock. Equivalently, take the connected components of the affine-A diagonal product walk. A singleton is treated as a trivial one-point clock.

Thus appending an odd loop a takes the current fixed-orientation count and multiplies it by 2^((a-1)/2+sum_i gcd(a,a_i)). This rule counts the fixed orientations of one permutation; it does not assume its action is the full symmetry group. The terminal weighted sum over odd partitions lambda is sum 2^r/z_lambda, where z_lambda=prod_j j^(m_j)m_j! is the centralizer order (equal loops may permute and each loop may rotate). This is the usual Burnside count interpreted as local gluing.

## Divisor profile: an exact state for appending loops

Keep c_d=# of loops having length divisible by d; only the odd d matter. Then
r=(sum_d phi(d)c_d^2 - c_1)/2,
and appending a changes the cross-track count by sum_(d|a) phi(d)c_d. This follows from gcd(a,b)=sum_(d|a,d|b) phi(d). Alternatively the direct sum of rational cycle representations has c_d copies of Q[zeta_d]. Its commuting algebra has dimension sum phi(d)c_d^2. The edge-track count is half that dimension minus half the number of vertex loops. This is the arithmetic tensor contraction: the shared tracks are the multiplicities of matching character packets, not a numerical coincidence.

The profile is the coarsest exact state if *arbitrary odd loop continuations* must be read. Suppose two histories give the same new cross-track count for every appended odd a. Test a=1, then increasing odd a; subtract the proper-divisor terms. Since phi(a)>0 the two c_a agree by induction. Recover each m_j from c_d by multiples inversion. So this local reading rule can organize all terms, but cannot identify different odd partitions while retaining all one-loop continuation reads. For a concrete example, 9+1+1 and 7+3+1 each have seven tracks and size 11. Appending 7 gives respectively three and nine cross-tracks. It is not safe to keep just n and the current count.

At 11, only twelve odd partitions feed the answer. Their track counts in the order
1^11, 3+1^8, 5+1^6, 3+3+1^5, 7+1^4, 5+3+1^3,
3+3+3+1^2, 9+1^2, 7+3+1, 5+5+1, 5+3+3, 11
are 55,37,23,25,13,13,19,7,7,11,9,5. Weighting by the centralizers gives A000568(11)=903753248. In particular the Paley multiplier x->3x on F_11 contributes the type 5+5+1 with eleven independent tracks; the translation x->x+1 contributes the type 11 with five.

## What actually matches the level-11 newform

The optimal curve X_0(11), LMFDB 11.a2, has the equation y^2+y=x^3-x^2-10x-20 and split I_5 at 11. Indeed the minimal discriminant is -11^5, the reduction is nodal at (5,5), and its tangent cone has two rational slopes (satisfying s^2=3 modulo 11). The cycle of rational components of the regular nodal model is the affine A_4 diagram. The identity-component torus over F_11 has ten rational points, whose order-five subgroup is the same order-five multiplier group used above after choosing a torus chart. This subgroup does not act on the five components by component translation: it lies in the identity component. The component translations instead come from the rational 5-torsion: the four nonzero rational torsion points (5,5), (5,-6), (16,60), (16,-61) all reduce to the node of the Weierstrass model, so they map isomorphically to the component group. Each generator of the square multipliers draws a five-cycle on each nonzero Paley shore; a generator of the component group draws the five-component cycle. At the diagram level, place rotation and the adjacency operator on a register: A=R+R^{-1}, the cyclic McKay adjacency (tensor by character chi plus chi^{-1}). This matches the two five-cycle registers up to generator and initial component; it does not identify the actions as unmarked arithmetic.

The isogenous X_1(11), LMFDB 11.a3, has the *same* newform but split I_1 at 11, hence not the five-component diagram. This is an exact control for the proposed transfer: keep the integral chart and marked cyclic action, not just the newform or its traces. No modularity claim for the tournament counting series follows.

Sources: [A000568](https://oeis.org/A000568); [Royle et al., Tournaments and even graphs are equinumerous](https://arxiv.org/abs/2204.01947); [11.a isogeny class](https://www.lmfdb.org/EllipticCurve/Q/11/a/); [11.a3, local reduction](https://www.lmfdb.org/EllipticCurve/Q/11/a/3).
