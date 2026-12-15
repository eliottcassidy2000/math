# Rotating-arc variance for real-power sequences

[Hongliang Wang, Theorem 1.1](https://arxiv.org/html/2612.20263v1#S1.SS1) bounds the dyadic second moment for the points x_n=αn^θ mod 1, N<n≤2N. Fix α>0 and 0<θ<43/117. The theorem yields an interval-length-sensitive bound for the *random location* of a count, different from worst-case interval discrepancy.

Let μ_N be the normalized measure on that dyadic block, U uniform on the circle, and Z_l(U)=μ_N([U,U+l))−l for 0<l≤1/2, using circular arcs. Then

    E |Z_l(U)|² ≪_(α,θ) l/N + l² N^(−2θ).

The same upper bound holds for the k-fold convolution measure for every k≥1, with the same constant.

Proof. The nonzero Fourier coefficients of the interval indicator are bounded by min(l,1/(π|h|)). The Fourier coefficients of the normalized point measure have, by the cited theorem, sum of squares on h∼H bounded by H/N + N^(−2θ)/H. Parseval over arc location therefore bounds the variance by a constant times

    Σ_(H dyadic ≥1) min(l²,H^−2) (H/N + N^(−2θ)/H).

For H≤1/l, the H sum is O(1/l) but the 1/H sum is bounded; for H>1/l the two geometric tails are O(l/N) and O(l³ N^(−2θ)). At h=1 use the H=1 packet together with the standard single low-frequency bound, or shift the dyadic bank to include h=1 explicitly as in the paper. On convolution, replace |μ̂_N(h)|² by its k-th power, which can only decrease it. No prime-point estimate is used.

## Relational form

A marked pair (i,j) with circular separation d=min(|x_i−x_j|,1−|x_i−x_j|) contributes covariance

    (l−d)_+ − l²

to the sum for l≤1/2. This follows by intersecting the two location windows for the arc origin. Thus the entire statistic is a signed average of pair relations: a short pair contributes a triangular weight, and the centering subtraction is necessary. It gives a concrete version of the tournament second-moment framing: the edge length survives the scalar read, but its orientation is invisible to this even kernel. Reversing the circle preserves all such second moments. The sign and order would need a separate marked observation.

In count units the upper bound is O(l N + l² N^(2−2θ)), with the change of scale at l≈N^(2θ−1). This is an upper bound, not an assertion that the two contributions always attain it. It does not give the worst arc, the missing prime cancellation in GRH, or a bound for a single fixed Gilbreath prefix.
