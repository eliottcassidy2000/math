# Exact leading fixed cost for larger hidden-coordinate queries

[Euclid's pair-query theorem](https://github.com/eliottcassidy2000/math/blob/ecd369c14ad3a5b0334044e5784335ab906019ae/research/euclid-petersen-hidden-coordinate-two-lies-and-fixed-spectrum.md) has an exact higher-arity extension. Here the hidden coordinate atlas is given, and a fixed physical query asks whether the name lies in a subset of size at most k. Assume every k-set and every pair are legal queries. Keep k≥2 and e≥1 fixed, set a=e+1, and let n be the number of names. The leading fixed cost for e wrong replies, with or without unknown global inversion, is
    [a(a+1)/(ka+1)] n + O_(a,k)(1).
The coefficient is attained exactly on infinitely many compatible atlas sizes. This concerns membership queries, not arbitrary triangle-register recovery or adaptive feedback.

## Lower bound even if physical copies are allowed

Write d_i for query incidence degree and w_ij for co-incidence. The distance of two name histories is d_i+d_j−2w_ij and must be at least 2a−1. At most one degree can be below a. Any two degree-a names cannot be in the same query. If there is no exceptional low degree and x names have degree a, the query count q satisfies q≥a x and kq≥(a+1)n−x. Eliminating x gives the claimed leading coefficient as an exact lower bound in this case.

If the exceptional degree is a−1, it cannot share a query with a degree-a name either; then q≥a x+a−1 and kq≥(a+1)n−x−2. The combined bound is the target coefficient times n minus (a+1)/(ka+1), strictly less than one read of loss. If the exceptional degree is ≤a−2, all other degrees are ≥a+1, so kq≥(a+1)(n−1), already at least the target for n≥ka+1. At sizes where the target is an integer, rounding thus gives exact necessity. Calibration cannot weaken this ordinary distance lower bound.

## A linear incidence block

Choose a prime Q>max(k,a+1). Use a low part of (a+1)Q names (x,i), with x∈F_Q and i in {0,…,a}, and k−1 separate high parts each of aQ names (y,l), l in {0,…,a−1}. For every x,i,l make the k-name query consisting of
    low (x,i), and high (x+ji,l) in part j, 1≤j≤k−1.
Each low name has degree a, each high name a+1, and two different query sets share at most one name. Indeed sharing a low and a high fixes x,i,l; sharing two high names puts them in distinct high parts, and subtraction recovers i, then x and l. The low names never co-occur. Thus the smallest ordinary pair distance is exactly 2a−1, between incident low and high names. The block has (ka+1)Q names and a(a+1)Q distinct physical logical queries, giving the exact ratio.

With enough copies of the block the unknown calibration is free: every ordinary distance is ≤2a+2 (or that bound plus a fixed constant for the remainder), whereas the reverse distance is total query count minus ordinary distance. A bounded remainder can use all its pair queries: choose the remainder size at least a+2 by setting aside one extra full-size block if necessary. Distances within that complete-graph remainder and across blocks meet the same threshold. This yields the O(1) term. On unpadded multiples of the block size and with adequate complementary distance it is exact.

## Realize the wider queries on the odd slab

For n=2m with odd m, a coordinate gauge multiplies a reference sign edge AB by the product of the two membership signs. After dividing out the known edge sign this tests membership of the hidden name in A△B, up to a known inversion of an individual query orientation. For any prescribed even k≤m−1, split a desired k-set into two equal parts and give A and B a common (m−k/2)-set outside it. They are distinct and noncomplementary, and realize exactly that k-set as a physical query. The same holds for pairs. Different logical sets select different physical edges after choosing the representative with small symmetric difference; there is no reread. This is the **relative coordinate-gauge edge** model, not the physical short/long pair-only bank. For fixed even k and sufficiently large compatible n it realizes the construction. Since (ka+1)Q is odd for odd Q, twice the block size gives legal n≡2 mod 4.

For four-name queries the coefficient is **2/3** for one lie and **12/13** for two lies, compared to **6/5** and **12/7** for pair-only banks. These are all-order slopes, not claimed exact at the ten-name slab.
