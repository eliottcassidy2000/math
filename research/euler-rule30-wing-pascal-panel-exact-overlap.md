# Exact overlap law for the Rule 90 masks on the Rule 30 wings

The [two-slab identity](https://github.com/eliottcassidy2000/math/blob/09078cbeb85767ee2fd0f1e474b564d8ec1ad25f/research/euler-rule30-sparse-two-slab-rule90.md) has an exact Boolean panel, before insertion of the actual Rule 30 source bits. Fix the read site, cut shift and one wing. Write B=a−δ−1+εI for the geometric label of an inward depth a. If B is odd or negative, that ray has no taps. Otherwise put D=B/2. Within the bounds in that identity D<M, and the times selected inside a slab of length M are exactly the submasks of D:

    r is selected iff r & D = r.

Indeed the earlier coefficient used d=D−r and required r&d=0. This is equivalent to addition without any carry, i.e. r being a submask. The longer left strip from the [28-site certificate](https://github.com/eliottcassidy2000/math/blob/4d7697f43d4080342e45e4d16739910749acba15/research/rule30-low-wing-twenty-eight-site-period-exclusion.md) simply extends the same panel; it introduces no different family of kernels.

## Overlap of two eligible rays

With S_D the set of marked relative times, S_D∩S_E=S_(D&E). Thus an entire common part, not just its weight, is retained by the AND of their labels. In particular adjacent eligible rays (their depths differ by two) have labels D,D+1. Write D=2^(k+1)u+2^k−1, where k is the number of trailing ones. Their common taps are exactly the submasks of 2^(k+1)u. For each such tap the first ray reads all 2^k low suffixes and the second ray reads suffixes 0 and 2^k. The symmetric difference has (2^k)·2^popcount(u) taps, and the union has (2^k+1)·2^popcount(u) taps. This identity describes geometric read addresses only: equal relative times in two different rays do not imply equal source bits.

## The full dyadic panel

Over a full m-bit address range, the matrix with rows D and columns r is the m-fold tensor power of the two-by-two subset-incidence matrix. Its 4^m cells contain exactly 3^m taps, and exactly binom(m,j) rows have 2^j taps. More generally the number of **ordered** triples (D,E,r) where both rows read r is 5^m: at a bit with r=0 there are four choices of the two labels, and at a bit with r=1 there is one. Thus the average intersection size is (5/4)^m whereas the square of the average row size divided by the time range is (9/8)^m. Treating the two masks as uniformly placed rows would underestimate their overlap exponentially. A width-28 improvement in the geometric strip should therefore not be interpreted as an independent set of new parity taps.

The tensor panel is the same modulo-two Pascal subset operator as in the Gilbreath comparison, but the forcing field in the two problems is not identified. None of these exact kernel counts supplies the missing nonzero Rule 30 interior witness.