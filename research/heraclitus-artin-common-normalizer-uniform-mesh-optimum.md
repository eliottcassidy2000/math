# A common normalizer makes uniform Artin bins exactly optimal in the inherited envelope

Recent scalar-mesh work gives [strict local retuning](https://github.com/eliottcassidy2000/absolute-shtuka/blob/87bf98e0e1594bf228b0087811f7ec211b193353/research/artin-equal-mass-stationarity-rigidity.md), [the fourth-order scalar coefficient](https://github.com/eliottcassidy2000/math/blob/8cdf9ce864e591a5bcd3d5afe8d1fe0ed23c1c28/research/ramanujan-artin-scalar-mesh-sharp-fourth-order-cost.md), and [the cost of integer seams](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e5636bbd08ab6e3c3c6c0d23c54ae9025f9caa12/sources/fermat-artin-adaptive-third-order-and-integer-wall.md). This note considers a different, explicitly source-restricted objective: reuse the original one-bin certificates, with their normalization, in one common-normalizer assembly.

## Exact price of rescaling the source certificates

Write K=730/c1², kappa=exp(epsilon T)c1/(40 epsilon), and let f(x) be the positive Artin scalar envelope in the [finite-bin source audit](https://github.com/eliottcassidy2000/math/blob/7c194e107d01a5fd98f060cde785fb1ab7dbcc50/research/heraclitus-artin-bin-mesh-factor-and-sharp-envelope.md). Let a_i be the left endpoint of cell i, h_i its width, H=max h_i, and B_i=kappa/h_i. In the original [one-bin certificate M35510](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M35510.lean#L16-L36), the nonnegative weights are normalized by B_i and have sum <=1. The tolerance in its error and same-atom correction is B_i² K h_i² f(a_i). The candidate calculation below assumes that all the individual cell certificates and the required support/floor conditions hold on the proposed mesh. For example the starting address in that original lemma is a_i=r_i h_i with integral r_i. It does not yet license arbitrary real-mesh arithmetic.

The weighted average [M34637.w544590](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M34637.lean#L15-L42) uses each of those costs linearly in that cell's weights. To use a single B and preserve the existing total-mass certificates by rescaling down only, choose B<=min B_i; cell i weights are scaled by B/B_i. The common-normalized profile then divides the resulting quadratic correlation estimate by B², as in [M14861](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M14861.lean#L137-L157). Consequently the resulting bound contributed by cell i is

    K (B_i/B) h_i² f(a_i).

It is not K h_i² f(a_i) except where B_i=B. The best conservative common choice is B=kappa/H, giving total coefficient K H sum_i h_i f(a_i) per group coordinate. The remainder from the deterministic estimate increases with H as well if one uses the source's uniform upper bound on the damped mass (rather than changes in the actual profile). Only the conservative downscaling certificate is being compared. Exact weight sums may permit a larger common B, and a new deterministic bound could change the objective.

## Uniform is the unique minimizer for all sufficiently fine fixed-count meshes

This is a scalar theorem in its own right. For any positive decreasing C² f on [0,X], define I=integral f, J=f(0)-f(X), L=||f'||_infty+X||f''||_infty/2, and h0=X/R. On all partitions into R positive cells, set Q(h)=sum_i h_i f(a_i), with a_i=sum_{j<i}h_j, and F(h)=max(h_i) Q(h). If h0 J<=I and 8X h0 L<I, then the equal-width partition uniquely minimizes F. For the constant case the conclusion holds for every R directly.

Proof: Q(h)>=I and the uniform Q0 obeys Q0<=I+h0 J by comparing each left sample to the right sample. Thus a competitive partition with max length H must satisfy H<=h0(1+h0 J/I)<=2h0. Write delta=H-h0. Its l1 distance from the uniform vector is at most 2R delta. Along the segment between the two vectors the maximum width is at most H. At any point along that segment,

    partial_j Q = f(a_j) + sum_{i>j} h_i f'(a_i).

Its distance from f(X) is at most H L: the missing integral over cell j costs H||f'||, and the left-sample error on the remaining cells is bounded by (||f''||/2)sum_{i>j} h_i². The total of the width differences is zero, so subtracting f(X) from every component of this gradient does not change its integral along the segment. Therefore Q(h)>=Q0-2RLH delta, and

    F(h)-h0 Q0 >= delta (Q0-2RLH²)
                 >= delta (I-8X h0 L).

Every nonuniform competitor has delta>0, hence strictly loses. No unconstrained stationary-point assumption is used. The uniform leading coefficient is X I/R. The different scalar objective sum h_i² f(a_i) has leading coefficient (integral sqrt f)²/R, strictly smaller for nonconstant f. The entire leading gain, not only the higher-order retuning terms, disappears in the conservative source-normalizer comparison.

A route still open is to certify larger common B from exact local probability mass rather than B<=min B_i, or to prove heterogeneous-normalizer arithmetic that keeps the square of each width. This result does not exclude either stronger route, or identify the unpublished absolute shtuka.

## Refinement using the pre-rounding mass slack

The [uniform-bin slack audit](https://github.com/eliottcassidy2000/math/blob/6b3bfc5f397c387c660ec783ff9555880c2e253b/research/hardy-artin-uniform-normalizer-mass-slack-2980.md) points out that [M35510](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M35510.lean#L128-L153) actually gives a subprobability mass bound q(h)=(2/5)exp(h/2) before relaxing it to 1. If this named one-bin estimate is available for each proposed cell, powers may be scaled up or down while keeping their original finite support. The largest common B certified using only q is min_i B_i/q(h_i)=kappa/[H q(H)] since h q(h) increases strictly. By the same linear reweight-and-quadratic-normalize calculation, the new objective is q(H) F(h). As q is increasing and positive, the uniqueness proof applies unchanged: the improved constant does not recover adaptive advantage. Both normalized deterministic remainder terms also increase with H q(H) if their uniform damped-mass bound is used. This does not cover optimization with sharper, cell-specific actual masses.
