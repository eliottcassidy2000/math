# Exact weighted trade distance with the seam unmarked

For a marked seam the [weighted inversion formula](./tournament-mersenne-based-swap-weighted-inversions.md) gives the cost immediately. Removing the seam is **not** just minimizing that formula over the two possible choices of cyclic origin. The exact circular distance is a minimum over integer winding numbers, with a dual circulation certificate. This concerns orders modulo physical translation; adjacent swaps may cross the old seam.

## Winding formula

Name the labels by their order in the initial walk, i=0,…,m−1. Let p_i be the position of label i in any linear representative of the target circular order. For i<j set I_ij=1 if p_j<p_i and 0 otherwise. Let w_ij be the actual replacement cost of swapping those two binary steps, independent of the rest of the order. Then the metric is

    min over k in Z^m  Σ_(i<j) w_ij | k_j − k_i − I_ij |.

Translation of all k by a constant is redundant. There is an optimizer with max(k)−min(k)≤m−1, since compressing any gap of at least two between occupied winding levels cannot increase any of these terms.

**Lower bound.** Lift a path of adjacent swaps on the ring periodically to the integer line. The labeled endpoints have lifts q_i=p_i+m k_i+c for a common offset c accounting for final rotation. For a pair i<j, compare the lift initially at i to all periodic copies of j. Relative endpoint order reverses in exactly |floor((q_j−q_i)/m)| translated pair classes, and each such crossing costs w_ij at least once. The floor is k_j−k_i−I_ij.

**Attainment.** Given k, choose c=−Σk_i, making Σq_i equal to the initial sum of positions. Extend q periodically by q_{i+m}=q_i+m. It is a bijection of the integer line, since the target residues are distinct. Any adjacent inversion of the destination values can be swapped periodically, including across the physical seam. Such a swap eliminates exactly one inverted periodic pair class and changes no other crossing count; it charges the cost of that pair. If no adjacent inversion remains, the destination array is an increasing bijection of the integers and hence a translate of the identity, and the preserved sum forces zero translation. Thus sorting pays exactly the formula. Independent translations of the realized rainbow packing are allowed by this definition of circular distance.

## Dual and a strict example

Any balanced signed edge circulation z on the ordered label pairs, with |z_ij|≤w_ij, gives the lower bound Σ z_ij I_ij: the winding terms cancel by flow conservation. The real-valued minimization has the same value as the integral one. To see this, round all coordinates with one common random threshold t∈[0,1), replacing each k by floor(k+t). Each difference rounds to one of its two consecutive surrounding integers, with the same expectation, and absolute distance from an integer is affine on that interval. The dual is also exact by finite linear programming duality, though the certificate below needs only the elementary lower bound.

For m=7 compare 0123456 with 0413625. The true circular distance is **204**, whereas every pair of linear rotations has weighted inversion cost at least **222**. An optimal winding is (0,−1,−1,0,0,−1,0). In lexicographic order of pairs i<j, the following signed flow has zero net at every vertex, fits the swap weights, and gives dual value 204:

    63,3,9,−15,3,−63, 45,−3,15,9,−3, 51,−3,−15,15, 63,3,−9, 63,−3, 63.

The linear-rotation check is only 49 cases: rotate each seven-letter word by all offsets, then sum w_ij for pairs ordered differently. This example is why marking and then merely minimizing over the mark does not account for genuine intermediate seam crossings.
