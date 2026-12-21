# Carry-threshold state compression upgrades arbitrary-shift odd-frequency decay to a power saving

Strengthen the [mixed-origin odd-frequency theorem](https://github.com/eliottcassidy2000/math/blob/e6bfe9a6512d9840bbae8e4a9f64f0bbf770842e/research/gilbreath-shifted-lucas-odd-frequency-decay.md) and [Hadamard's sharp aligned exponent](https://github.com/eliottcassidy2000/math/blob/94469d3002c0ffe7755695f44261c9c7298b0b14/research/hadamard-gilbreath-sharp-all-odd-frequency-mask-exponents.md). For any fixed odd-order root ζ≠1 and any fixed R, there exist C,δ>0 depending only on ζ,R such that every XOR of R shifted Lucas masks satisfies

    |sum_(i∈I) f(i) ζ^i| <= C |I|^(1−δ)

on every finite interval I. Unlike the previous cylinder-count bound, this is a genuine power saving, not a stretched exponential in binary depth. No assertion is made that the sharp aligned exponent survives arbitrary shifts.

## 1. Keep the carry thresholds instead of enumerating cylinders

It suffices to bound intersections of at most R masks. Shift to a length 2^h interval [0,2^h), absorbing its origin into each s_l. For j low digit levels let a_l(j)=s_l mod2^j. Let H_j be the Fourier sum over x in [0,2^j) satisfying every mask constraint below digit j; and F_(l,j) the same sum restricted to x<a_l(j). Use phase ζ^x. Retain the vector of at most R+1 threshold sums (including H), and let V_j be its largest modulus. Initially V_0=1.

For a next digit b∈{0,1}, the subtraction i−s_l has a carry from the lower j bits precisely when x<a_l(j). Its digit j is b XOR (digit j of s_l) XOR that carry. Therefore every constrained shifted bit at level j prescribes one inequality x<a_l(j) or x>=a_l(j). For fixed b all such tests intersect in a single ordinary interval of the lower-bit board, with endpoints among the thresholds and 0,2^j. Its Fourier sum is a difference of two retained threshold sums. At a partial threshold for F_(l,j+1), either the chosen high b precedes the threshold's high bit (whole allowable interval), equals it (truncate at a_l(j)), or exceeds it (empty). Consequently at any level with at least one constraint,

    V_(j+1) <= 4 V_j.

There is no enumeration of exponentially many carry patterns, because a full interval read keeps their ordering exactly.

For an unconstrained digit, writing z_j=ζ^(2^j), the updates are even simpler:

    H_(j+1) = (1+z_j) H_j;
    F_(l,j+1) = F_(l,j)                    if digit j of s_l is 0,
                H_j + z_j F_(l,j)         if it is 1.

Thus an unconstrained run of length ℓ has V growth bounded by a constant times 2^(αℓ) when α>0, where α is the aligned maximal-free-coordinate exponent. Indeed |H_(j+t)|<=C_ζ 2^(αt)|H_j| by periodicity, and the cumulative additions to each F are dominated by this geometric sum. The constant depends on ζ but not on the run length or shift. When α=0, all |1+z_j|<=1 and the run costs at most ℓ+1.

Finally tests above h depend only on the carry into that block: for each mask an upper condition accepts neither, both, or one of x<a_l(h), x>=a_l(h). Their intersection is another threshold interval. The final Fourier sum is a difference of two of the retained sums, bounded by 2V_h. The reasoning works also for negative shifts, using their Euclidean quotient and residue and the usual Lucas parity periodicity.

## 2. Dense/sparse threshold gets an actual power saving

If any mask uses at least u constrained digits among the first h, its support on the whole board is at most 2^(h-u), even with higher constraints. Otherwise the total number K of distinct constrained levels is at most R u. There are K+1 unconstrained runs of total length h−K. The preceding recurrence gives:
- for α>0, V_h <= 4^K C_ζ^(K+1) 2^(α(h−K));
- for α=0, V_h <= 4^K product_runs(ℓ+1) <= 4^K ((h+1)/(K+1))^(K+1).

For α>0 choose a sufficiently small constant κ>0 with κ log₂(4C_ζ) < (1−α)/2 and set u=floor(κh/R). Then the sparse bound is at most C 2^((1+α)h/2); the dense bound is O(2^((1−κ/R)h)). For α=0 choose κ=1/64, say; the displayed entropy bound is <=2^(h/2) for all sufficiently large h and K<=κh. The dense bound again saves a fixed positive exponent. This proves the claimed power saving for every intersection, and then for the XOR by its finite inclusion-exclusion expansion (the empty constant term has bounded odd-frequency sum).

Arbitrary intervals decompose into dyadic subintervals with at most two of each size; the geometric sum of the resulting bounds is O(|I|^(1−δ)), reducing δ if needed. Thus every odd-period projection is uniform up to O(|I|^-δ) relative error, and the minority-density mismatch floor for mixed-origin banks follows with a power-law error.

The structural advance is the finite **carry-threshold vector**. A whole shifted mask intersection requires only R+1 partial sums at each digit, with exactly the comparison predicates used by the next carry. It replaces the previous proliferation of separate cylinder partitions, and is analogous to the archive's parity half-leg and shared-gate methods. This yields quantitative certified-lane separation; it is not a prime adjacency theorem.

## 3. Sharper norm: constrained columns cost nothing, unconstrained runs cost a bounded geometric sum

The threshold **interval** vector improves the earlier partial-sum norm and makes the power explicit. At stage j retain the Fourier sum on each of the at most R+1 disjoint ordered intervals cut by a_l(j) in [0,2^j), and let W_j be their l1 norm. The carry tuple is constant on each such interval. If a digit has any constraint, every old interval has at most one allowed bit b, since a specified shifted digit determines b for its fixed carry. Appending that bit maps the old interval entirely into one interval of the new carry partition; the Fourier multiplier is a unit complex number. Merging can only decrease l1. Hence W_(j+1)<=W_j at a constrained column.

For a run of ℓ unconstrained columns, write the next lower address as x+2^j y. The next thresholds are a_l(j+ℓ)=2^j q_l+a_l(j). Within any old carry interval, the new comparison is y<q_l or y<=q_l, depending only on the old carry. These comparisons partition y into at most R+1 ordinary intervals, independently of the exact x in the old interval. On each such interval the high-coordinate Fourier multiplier is the geometric sum of ζ^(2^j y), of modulus at most

    G_ζ=max_{j,start,end}|sum_(y=start)^(end−1) ζ^(2^j y)| <infty.

For an odd order t it is <=1/sin(π/t); at t=3 it is exactly1. The finiteness is forced by the nontrivial odd root across all dyadic scales. Therefore every whole unconstrained run costs at most K_ζ=(R+1)G_ζ, independent even of its length. This improves the earlier per-run bound whose geometric-product normalization could grow with depth. At the final stage any high-bit acceptance is a union of old carry intervals, so the Fourier sum is at most W_h.

For K distinct constrained levels there are at most K+1 unconstrained runs, and

    |Fourier sum of intersection| <= K_ζ^(K+1).

Retain the dense mask size bound from section 2. If all R masks have fewer than u constrained low bits, K<=R u. Choosing u=floor(h/(1+R log₂ K_ζ)) balances dense and sparse estimates, proving the explicit exponent

    δ = 1/(1+R log₂[(R+1)G_ζ]),
    |sum_I f(i)ζ^i| <= C_(R,ζ) |I|^(1−δ).

The XOR expansion and arbitrary-window dyadic summation are as before. In the period-three case G_ζ=1, so δ=1/(1+R log₂(R+1)). This exponent is not claimed optimal. The improvement comes from retaining the disjoint carry intervals rather than repeatedly converting them to independent partial sums: constrained columns are then contractive, and a long unconstrained column block is one geometric phase read. This is the actual mixed-shift analogue of the archive's shared parity seam.
