# Exact packet length for identifying biased iid cooling limits

The [iid packet classification](https://github.com/eliottcassidy2000/math/blob/639c579b8ded05af74567468343c87e75abe8e7e/research/gilbreath-iid-cooling-complete-subsequence-classification.md) gives distinct laws indexed by an integer offset s and a positive integer high-bit weight w, in addition to the fair law. The laws are not necessarily distinguishable in short packets. Fix the biased endpoint parameter p in (0,1), p≠1/2, and allow offsets
    
    −D ≤ s < 2^m,  m≥1, D≥0,

and arbitrary w≥1. The **smallest sufficient contiguous packet length is exactly max(D+1, 2^(m−1)+1)**. Here the data are the exact law of the packet, not a statistical estimate from one realization.

## Upper bound

A test indexed by e is the XOR with polynomial (1+X)^e, using e+1 consecutive positions. For s=−d the first d sign moments (e=0,…,d−1) vanish, and the moment at e=d is nonzero and determines w. The fair law has none. For nonnegative s the e=0 moment is nonzero, and the binary logarithmic exponent of each moment is h(e)=w+popcount(s+e); in other words the moment is (1−2p)^(2^h(e)). The sign of 1−2p is immaterial because w≥1.

Read h at e=0 and e=2^j, j=0,…,m−1. The difference h(2^j)−h(0) is 1 precisely when bit j of s is zero: adding 2^j otherwise carries through a nonempty run of ones, and the weight change is one minus the length of that run. These m comparisons recover s, and h(0) then recovers w. No full list of packet moments is needed.

## Matching obstruction and the size of the first signal

Let h=2^(m−1). The positive-offset laws (s,w)=(0,w+1) and (h,w) have the **same entire law** on every packet of length at most h. For any XOR test polynomial of degree <h, multiplication by (1+X)^h=1+X^h makes two disjoint translated copies, exactly doubling its support size; increasing w by one has the same effect on every sign moment.

The first distinction, at length h+1, has exact total variation θ²(1−θ²)/2, where θ=(1−2p)^(2^w). Indeed the shifted law in spin notation is Y_i=Z_i Z_(i+h) for independent Z of mean θ. Among the h+1 outputs only Y_0 and Y_h share a Z; their individual means are θ² in both laws, and their product mean is θ² rather than θ⁴. All middle outputs are independent of the pair and of one another. The binary-pair formula therefore gives the stated total variation.

For the negative endpoint s=−D (when D≥1), every test polynomial of degree below D has order of vanishing below D at X=1, so its nonconstant sign moment is zero. Thus length D cannot distinguish it from the fair law. At length D+1 only the nonzero test multiple of (1+X)^D has nonzero moment; the total variation from fair is exactly |(1−2p)^(2^w)|/2. These give both lower bounds and show why the first visible signal can nevertheless be very small at large w.

This distinguishes packet processes only in the stated iid model. It does not identify a cooling parameter from actual prime gaps or equate the integer fold with Pascal dynamics.
