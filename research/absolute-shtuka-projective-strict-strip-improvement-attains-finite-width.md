# A strict improvement over the disk must attain its optimum at finite strip width

Let c_disk=log(π/6)−1 and c_J be the optimal fixed-width coefficients for primitive projective determinant products. The [real tightness and strip dichotomy](https://github.com/eliottcassidy2000/math/blob/ea8328c5aa1035cac59e084e40f06abc9706b790/research/absolute-shtuka-projective-unconditional-real-tightness-and-strip-dichotomy.md) shows the global limit e*=min(c_disk, inf_J c_J). Here is a stronger consequence:
```
If e* < c_disk, then c_J = e* for some finite J.
```
Thus the decreasing strip minima cannot approach a strictly better unattained value only as J→∞. The statement does not bound J or settle whether e*<c_disk occurs.

## 1. Recover an honest minimizer of the strip problem if it wins

Take exact minimizing finite frames. In the two-anchor charts of the tightness proof they have a uniform bound on the average log^+ length: both anchor rows have bounded average log^+(|det|/N), and the two normalized coordinates are their signed determinant reports multiplied by a factor bounded above and below. After rotation and a subsequence, the normalized row spacing h_N tends to h>0. The fine-mesh case is impossible under the strict improvement assumption by the disk inequality.

Represent each direction in the upper half-plane. A possible direction on the horizontal central row has mass 1/N and can be discarded. The limit is a probability measure supported on rows jh, j≥1, by tightness. If x is the horizontal coordinate on row j, read slope t=xh/j. The determinant of two limit columns on rows i,j is ij(t_j−t_i). The row measure in t has density at most φ(j): before taking the limit, a reduced lattice basis has vertical spacing h_N and horizontal period 1/(Nh_N). On row j, primitive coordinates in a run of j horizontal steps occur exactly φ(j) times. The transformed run has length 1/N in t. This gives the density bound on every fixed interval. Write α_j for the row masses.

By Fatou and the bounded log^+ length average, Σ_j α_j log j is finite (h>0). Use the global small-determinant bound first to cut the negative part of log, then let the positive clipping threshold increase. This gives limit-measure energy at most e*. Thus its slope log-distance energy is finite too: subtract the integrable label term log i+log j. For the positive part one also has log^+|t-s| bounded by a constant plus log^+ lengths of the two columns.

Replace each slope row by its centered saturated interval of length α_j/φ(j). By the pairwise one-dimensional rearrangement and saturation argument in the [strip formula](https://github.com/eliottcassidy2000/math/blob/5f7eb6d033ba46c33fa2747c30c34fec5ff134ce/research/absolute-shtuka-projective-fixed-strip-two-row-optimum.md), no individual pair of row measures increases its log energy. This remains valid after summing countably many row pairs. In fact the new slope support is in [−1/2,1/2], and its potential at the origin is
```
U(0) = Σ_j α_j [ log(α_j/(2φ(j))) − 1 ] > −∞ .
```
To check finiteness, use φ(j)≤j and the entropy bound −Σ α_j log α_j ≤ log ζ(2)+2Σ α_j log j, obtained by comparing to the probability proportional to j^(−2). The potential U(t) of this mixture satisfies U(t)≥U(0): the potential of each centered uniform interval is increasing in |t| (differentiate its elementary log integral). Thus its full log energy is absolutely integrable.

The resulting profile has energy at most e*. Conversely truncate wherever j>J and divide the retained masses by c_J' = Σ_{j≤J}α_j. Rescale slope lengths by 1/c_J' to keep the original density caps. The finite profile energies converge to the original by absolute integrability of the slope log and of the label term, since the added log scaling is −log c_J'→0. Finite strip profiles are realizable by frames, so their limit is at least e*. The saturated countable profile therefore attains e*.

## 2. An occupied row has a bounded label

Fix any occupied row i, and put b_i=α_i/(2φ(i))>0. For an occupied row j the marginal cost of increasing its mass is
```
2 log j + 2U(b_j),              b_j=α_j/(2φ(j)).
```
Indeed increasing interval mass adds half at each endpoint to first order, and U is even. For a transfer between two occupied fixed rows, all endpoints involved are positive in absolute value. The potential is continuous there: all sufficiently large label intervals shrink into an arbitrarily small neighborhood of zero, and each of the finitely many remaining uniform potentials is continuous. The quadratic error from changing the two intervals is O(δ² log(1/δ)), by integrating the locally integrable log kernel over intervals of length O(δ). Hence a transfer from j to i would improve the energy unless
```
log j + U(b_j) ≤ log i + U(b_i).
```
Since U(b_j)≥U(0)>−∞, every occupied j is at most i·exp(U(b_i)−U(0)). The minimizer has finite support. Choose J above that support to conclude c_J=e*.

All optimization concerns the primitive rank-two determinant product. No conclusion about absolute-shtuka reconstruction follows.
