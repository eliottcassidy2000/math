# Arithmetic progressions lose exactly half the no-witness exponent

In the [random prime-order circulant model for Erdős #902](https://github.com/eliottcassidy2000/math/commit/c05ccff2837d570ab564efd4a8cc0f7d336c4dc6), the ordinary k-set absence probability is exp(−p/2^k+o(1)). For a k-term arithmetic progression, it is instead
[
\Pr(\text{no common dominator})=\exp(-p/2^{k+1}+o(1))
]
when p=Θ(k²2^k). The exponent reduction is exact, not just an overlapping-pair bound. This treats a specific exceptional orbit type, not the unrestricted minimum in #902.

An affine relabeling reduces the target set to {0,1,…,k−1} without changing the random law. With L=(p−1)/2, write the selected signs at differences 1,…,L as an independent fair binary tape. The remaining differences show its reversed complement. A candidate witness tests an interval of k successive differences. Crossing difference zero is forbidden, and crossing between L and L+1 tests opposite signs at the adjacent pair {L,−L}, so it is impossible. Therefore there is no witness precisely when the independent L-bit tape has neither an all-zero nor an all-one run of length k.

For an exact finite count, choose the first sign in two ways and record the successive maximal run lengths. There is a bijection from valid tapes to first signs times compositions of L with parts in {1,…,k−1}. In particular their probability is
[
2^{1-L}[z^L]\frac{1}{1-z-z^2-\cdots-z^{k-1}}\quad(L\ge1).
]
Unlike testing all k-windows, counting the beginning of each long run removes the entire redundant succession of later successful windows.

For an asymptotic proof, let B_i be the event that bit i starts a monochromatic k-run (the previous bit, if present, must have the other sign). Then P(B_1)=2^{1−k}, and P(B_i)=2^{−k} otherwise. Only starts at distance at most k are dependent. Distances less than k give incompatible events (their k-runs overlap and the later start requires a change). At distance exactly k, conditioning on the earlier run fixes the predecessor of the later one; the joint probability is at most 2·4^{−k}. Hence the Suen pair sum is O(L4^{−k}), the local dependence parameter O(k2^{−k}), and the expected run-start total L2^{−k}+O(k2^{−k}). Suen's upper bound gives exp(−L2^{−k}+o(1)). For the opposite inequality, set local lemma variables z_i=P(B_i)(1+16k2^{−k}); for sufficiently large k, z_i times the product of (1−z_j) over its at most 2k neighbors is at least P(B_i), by the union bound on that product. The product lower bound then gives exp(−L2^{−k}+o(1)), since Lk4^{−k}=o(1). This uses the same [Suen bound](https://doi.org/10.1002/(SICI)1098-2418(199810/12)13:3/4%3C467::AID-RSA15%3E3.0.CO;2-W) and local lemma as the source model.

The two opposite orientations of an interval are thus the same independent tape read, not two independent banks. This is a direct orbit-level explanation of the exponent. Although progression targets have exponentially larger failure probability than ordinary targets, there are only O(p) progression translation classes, so their expected failures still vanish at the sharp global threshold.
