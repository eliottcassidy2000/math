# Three Pascal bands have a Fano obstruction; tolls have named double ranks

Two independent extensions of the current calibrated Gilbreath ribbon: a limit on the [two-band graph register](https://github.com/eliottcassidy2000/math/blob/9be703a462fd3a441e60899e0ade55764c436608/research/gilbreath-prime2-phase-register-two-band-graph-rank.md), and a per-specialization version of the [shared ordinary toll tariff](https://github.com/eliottcassidy2000/math/blob/7b3e7157ffdf1088b818a2dfc3f1e16074795760/research/gilbreath-prime2-three-view-shared-toll-budget.md). The first is an abstract rank-model result; the second gives necessary conditions under the same prime anchor and cap. Neither establishes first failure or proves Gilbreath.

## Exact three-band contraction and the graphic boundary

Use X=x^(d−s)(1+x)^s, Y=x^-1 X, y=1+x and three offsets s−d in {u,u+1,u+2}. Multiply by x^(u+3); a common factor y^i, for i the least used index, may be removed after expansion. The resulting high spans have these columns (numbers are y-exponents, so addition is XOR):

    s−d       X                       Y             X+Y
    u         s+s+1+s+2+s+3           s+s+2         s+1+s+3
    u+1       s+s+2                   s+s+1         s+1+s+2
    u+2       s+s+1                   s             s+1

A concurrent [independent three-band calculation](https://github.com/eliottcassidy2000/math/blob/e2fb9fb3eb0810da715cd677c682559b5f413a70/research/gilbreath-prime2-three-band-fano-minor-and-bounded-width-rank.md) also found the Fano obstruction, by contracting a four-mark column rather than an ordinary singleton-to-star edge. It supplies a separate bounded-width elimination algorithm. Here the first X is y^s(1+y)^3, the unique nonedge type. Every other column is a graph edge, using a shared omitted vertex * for singleton columns. Contract their graph components by disjoint-set unions. Map each remaining four-mark column to the XOR of its components, using * as in the two-band proof. Then

    full uncropped rank = number of successful edge unions + binary rank of residual columns.

This is exact: the span of the ordinary incidence columns is the kernel of the component-parity map, with the coordinate of the component of * omitted. This also gives an iterative implementation: zero residuals are deleted, two-component residuals are new ordinary edges, and the operation repeats until only genuine four-component residuals remain. Cropping and tensor cancellations can only lower this rank.

Ordinary graph rank cannot replace this residual elimination in general. In the abstract usable-generator pool take four labels i through i+3. Select the four-mark X of the first band at i; the middle-band X at i and i+1 (edges 02 and 13); the third-band X at i,i+1,i+2 (edges 01,12,23); and the third-band Y at i and i+3 (edges 0-* and 3-*). Labels 0..3 are relative to i. Contract 0-*. The latter star edge now supplies 03, and the other five pair edges survive. The six pair edges and the four-mark column are precisely the seven nonzero vectors in the even-parity subspace on four labels. This is the rank-three Fano matroid, which a graph cannot realize: a simple graphic rank-three matroid has at most six edges, and minors of graphic matroids stay graphic by edge deletion and contraction. The explicit integer column masks are 15,5,10,3,6,12,1,8; deleting the first coordinate after contracting column 1 leaves 14,4,10,2,6,12,8 of rank three. Any additional generators can be deleted for this minor. This construction concerns allowed labelled high generators, not the temporal realizability of a prime route.

## Which bank can charge two for an ordinary toll?

An ordinary coterm has the same four-case outer-product table before low filtering. For phases 00,01,10,11 its rank-capacity vector in (even,mixed,odd) is respectively (1,1,2), (1,1,1), (2,1,1), (1,2,1). Filtering can only decrease these capacities. A bank can charge the second rank only in its own named phase, and only if both low pieces survive in the corresponding unfiltered matrix; using all atoms with that phase instead remains safe. In particular every two-bank subtotal costs at most three per ordinary atom, while all three together cost at most four.

Let T count ordinary atoms, and T_i count those that could charge two in bank i. Euler's cap gives T<=1104. Each physical bank after high differences and two column deletions starts at no less than 6141. If r_i is the rank of its remaining free matrix, then

    r_i >= 6141 − T − T_i;
    r_i + r_j >= 8970  (distinct banks);
    r_even + r_mixed + r_odd >= 14006.

The pair bound uses 2·6141−3·1104. Its value is not an improvement on the endpoint count obtained from the three-view sum; it is an extra veto when free directions cluster in the wrong bank. For example, outside M address cells suppose every free corner is a nonwrapping phase-00 corner. The free mixed rank is at most 2M. Therefore

    2M + T_mixed >= 5037.

If none of the ordinary atoms can charge two in the mixed bank, then M>=2519, instead of the unconditional phase-veto floor 1966 on this ribbon. The analogous implications use nonwrapping phase 01 for even and 11 for odd. These formulas allow measured toll phases or an exact joint high span over free and ordinary directions to strengthen the test without assuming the three views are independent.

This is the same contraction discipline as the tensor rank examples: ordinary components can be identified first, but residual arity four cannot be treated as four independent directions or as a single ordinary graph edge.

## Sharper tariff after exact ordinary cancellation

The subsequent [one-atom-per-even-toll proof](https://github.com/eliottcassidy2000/math/blob/6f2ccd0b00d684b9f41117a57ace82bb44f87108/research/gilbreath-prime2-one-ordinary-atom-per-even-toll.md) replaces T<=1104 by T<=736. Its cancellations and paired-corner replacements give literal ordinary atoms before any of the three views, so apply the phase table to their **new** shifts and degrees, not the deleted tags. This now gives r_i+r_j>=10074 and the single-bank condition 2M+T_mixed>=5405. In particular with no surviving potentially double mixed tolls the exceptional-cell count must be at least **2703**. The all-bank lower bound is now 15480 by that proof. The corresponding individual and paired inequalities apply beside it.
