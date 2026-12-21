# Choose the pins and the children together: 1759 Moore ties

Conditional on the degree-57 Moore graph, the farther-neighbor rank ceiling has a certificate with 1759 positive ties at dyadic depth six. Replace Hall on a prechosen pin set by Rado's independent matching: pick the eigenmode basis and its distinct children simultaneously. Keep a full outside shore untouched for the center cuts.

## Sixth moment, with sixteen complementary shores

Use [Hadamard's repeat-aware sixth-moment bound](https://github.com/eliottcassidy2000/math/blob/94166949ac531ab53478bdcff28367c704c1d27d/research/hadamard-moore-sixth-moment-complement-1764-ties.md) with b=16 complementary shores, not 17. With the identical expression for the sixth moment and q(x)=10x^3-14x^2-226x+189, the expected trace ratio at -8 is at most 6012983592372556800/422021481381339840<15. Indeed substitute b=16 and coefficients [189,-226,-14,10] in that integer replay. Some complementary bank therefore has at most fourteen -8 modes on the shore-contrast space. The complementary dimension identity then bounds the +7 modes supported on the 41-shore pruning bank S by k=1672-16*55+14=806. In what follows write k0<=806 for the actual dimension, and K for that supported eigenspace. Coordinates on S give a linear matroid of rank k0.

## A local dimension bound substitutes for fixed-pin Hall

Let Q be the +7 orthogonal projection on the full leaf shore-contrast space, zero on the shore constants. If U is any subset of S, let d(U) be the dimension of K supported on U. The principal compression Q[U] is PSD and has eigenvalue 1 on all those directions. Thus d(U)<=tr(Q[U]^2). Each row sum of squares on the full pruning bank S is exactly c=143/315. To check, on a diagonal entry Q=440/840; on the other 55 positions in the same shore Q=-8/840. In each of the forty other shores of S the matching entry is 55/840 and the other 55 entries have Q=-1/840. These entries follow by applying (A_leaf+8I)/15 on contrasts and subtracting its shore-constant part. Consequently d(U)<=min(806,c|U|).

Reserve one of the 16 exterior shores and use the remaining 15 for child labels. For U of size s, counting exterior neighbor degrees with the centered 15/2 spectral norm gives
    |N(U)| >= g(s) = 225s/[225/4 + (15-(225/4)/41)s/56].
The matching sends the shore means to the uniform count s/56 on each child shore, orthogonally to the contrasts. The contrast squared norm is at most s-s^2/(56*41); Cauchy-Schwarz yields the displayed bound. Since g increases and g(s)/s decreases, it is enough to check at s=806/c that g(s)>=806. Equivalently
    (225/4)c + (15-(225/4)/41)*806/56 = 1017965/4592 < 225.
Thus |N(U)|>=d(U) for every U. The rank of the coordinate functionals on S minus U is k0-d(U). The independent-matching form of [Rado's theorem](https://www.math.ens.psl.eu/~benoist/refs/Oxley.pdf#page=426) now gives k0 pivot coordinates matchable to distinct outside leaves. This condition is weaker than requiring every set of k0 pins to be matchable, and is exactly what the construction needs.

## Build the ties

Keep the resulting pivots, remove every other vertex of S, and reparent each assigned outside leaf to its pivot. The spanning, rational-flow and positive-tie proofs are those of the [39-shore construction](https://github.com/eliottcassidy2000/math/blob/161dac531e7a3e64542daa842bbde96c69856e1e/research/gauss-moore-39-shore-hall-moment-1826-ties.md). Briefly: the -8 projector is injective on removed coefficients; each pivot has allowed flow zero but its new child has nonzero singleton cut; no center cut is identically zero because the reserved shore is untouched. For the reserved center itself, its original cut projects to -7p_b-p_o; any other outside center distinguishes this lift from a removed-label vector in the kernel (the root row is zero and that other center's row is 1). Orient every edge by a generic rational flow in the -8 space vanishing on removed vertices. Use the absolute flows as positive proof weights with the common displacement, at denominator 64. All tree differences are then forced to vanish and span the +7 affine kernel.

The resulting count is at most 3249-41*56+806=1759, 29 above the lower bound 1730. No existence claim and no optimality at depth six.
