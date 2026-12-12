# Noisy occupancy inversion from any padded rank

Extends the top and bottom cases in [the sharp empty-mark inverse](https://github.com/eliottcassidy2000/math/blob/6ebf7728e7fdd66a5ffc291e5dc0aa8343f69cf7/05-knowledge/results/shared_crt_gram_empty_mark_sharp_noisy_inverse_erdos_20261212.md). For D marks, read the ordered old spectrum (removing its one structural zero), and rank j from the bottom of the padded matrix restricted to the old D coordinates, retaining any zeros there. Put
```
k = max(2, j−1, D−j+1).
```
The optimal uniform inverse exponent for sorted occupancies under spectral error ε is 1/k. Thus for D=2 both reads have exponent 1/2, and for D≥3 the middle ranks can be better than the top one.

Let P(x)=prod(x−p_i), Q(x)=prod(x−q_i). The old reads give the ordered critical points of P and Q, matched within ε. The new read gives the j-th roots of F_P=(P+xP')/(D+1) and F_Q, matched within ε. Rank-one interlacing puts the j-th root for P between p_(j−1) and p_j if j≥2. The j=1 case is the coefficientwise O_D(ε) and Rouché bound from the linked proof, sharp by shrinking a whole isospectral profile toward the uniform point. D=2 also follows there, so assume D≥3 and j≥2; then 2≤k≤D−1.

## Local estimate and Rouché matching

Set η=C_D ε^(1/k), taking the constant large and considering ε small so η≤1. Surround all P-roots with discs of radius η (slightly vary the radius if necessary to avoid tangencies). For each boundary point y, take a nearest root p_* at distance η. Select the k+1 nearest P-roots to p_*, breaking ties to make a consecutive ordered block, and let R be the larger of η and their greatest distance to p_*. Each outside root has distance d_i=|p_i−p_*|; to keep all factors ≥R in the estimates use D_i=max(R,d_i). A consecutive block of k+1 roots contains both p_(j−1),p_j: its start is at most D−k≤j−1, and its end at least k+1≥j. So the measured root of F_P, and up to ε that of F_Q, lie in this local interval.

The k internal critical points of P are inside the interval by interlacing. Pair each other critical point to the farther neighboring outside occupancy on its own side of the block, obtaining one per outside occupancy and distance at most d_i from p_*. The corresponding Q-critical points are within ε. On the disc |x−p_*|≤3R, the derivative factor sizes are therefore at most O_D(R) for the k internal factors and O_D(D_i) outside. Use the telescoping difference of the products to obtain
```
|P'−Q'| ≤ C_D ε R^(k−1) prod_out D_i.
```
The same factor-product estimate without ε gives this bound for |F'_P| and |F'_Q| divided by ε, since differentiating their derivatives may remove at most one factor and R≤1 (a harmless bounded change of constant handles the disc endpoints). Evaluate P−Q at the j-th root of F_Q using the padded equation, the nearby F_P root, and the derivative difference; then integrate P'−Q' to y. This bounds |P(y)−Q(y)| by C_D ε R^(k−1) prod_out D_i.

At y all root distances are at least η. Of the k+1 chosen occupancies one is at least R/2 from y, taking the farthest when R≥2η and using the boundary inequality otherwise. Each outside occupancy has distance at least a constant times D_i from y, by subtracting η when d_i≥2η, otherwise using the boundary inequality. Therefore |P(y)|≥c_D η^k R prod_out D_i. The error ratio is O_D(ε R^(k−2)/η^k), strictly below one for sufficiently large choice of C_D. Rouché gives equal counts in each union component. Each has diameter at most 2Dη, so the sorted matching has error O_D(η).

## Sharpness

To realize exponent 1/(D−j+1), place D−j+1 distinct occupancies in a cluster of width δ, above j−1 isolated, distinct positive occupancies. Keep the sum one by using a centered cluster around its prescribed limiting height. At δ=0, negative rank-one interlacing leaves D−j equal padded eigenvalues at the cluster and exactly j simple isolated padded eigenvalues below it; in particular j is isolated. This follows also by compressing the cluster to its constant vector and observing that all remaining diagonal entries in that rank-one problem are distinct and have nonzero weights. Change P by a sufficiently small nonzero constant times δ^(D−j+1). In the scaled cluster the roots of the limiting polynomial undergo a small constant shift and remain distinct and real, so the cluster moves by order δ. The other roots persist, and the sum remains one. The old spectrum is exactly unchanged; the isolated j-th padded read moves only by order δ^(D−j+1).

To realize exponent 1/(j−1), put a cluster of j−1 below the other distinct positive occupancies. The padded j-th eigenvalue is again isolated, now above the cluster. The same vertical perturbation gives this lower obstruction. Take the larger cluster size. Rational physical approximants preserve the orders by choosing entry errors much smaller than the spectral scale, as in the linked proof; exact rational isospectral paths are not needed or asserted.
