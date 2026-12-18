# A square-pyramid alphabet for the four-pin sparse face

For integers x_i≥0 with sum x_i≤N, decide whether at most one of four excess exponents is positive by a homomorphism to a finite group and a final bit. Let A(N) be the smallest image size. The current bracket is

    (49/108)(N−1)^3 ≤ A(N) ≤ (39/64)N^3 + O(N²)   (N≥1).

The upper bound uses one **odd cyclic** report. This extends the [all-threshold exponent result](https://github.com/eliottcassidy2000/math/blob/a21a0c085507a72c5b02dbe49e14daed80378b0b/research/littlewood-gilbreath-all-face-threshold-report-exponents.md) and the [independent moment-coordinate construction](https://github.com/eliottcassidy2000/abstract-structures/blob/eba477b6687058b5d929f70781daae59fb35ca9b/abstract-concepts/gilbreath-multiface-threshold-sparse-moment-exponent.md) with an explicit smaller carrier and an exact lattice certificate. It does not identify the optimal leading constant.

## Fold the tetrahedral exponent domain onto a square pyramid

Write s=sum x_i, u=x_2+x_3, v=x_2+x_4. The quotient Q=(u,v,s) is surjective on the integer lattice. Its primitive kernel generator (1,1,−1,−1) has two positive coordinates and two negative coordinates. Every nonzero kernel difference needs at least two occupied coordinates at **both** endpoints, so it cannot change the decision bit. This is a true quotient: (1,1,0,0) and (0,0,1,1) are identified, not just approximated.

At each integral height s, the projected states are exactly 0≤u,v≤s: choose x_2 in [max(0,u+v−s),min(u,v)] and recover all other coordinates. The accepted states project to the four corner rays (and zero); all other grid points are rejected. In particular, for s>0 a corner forces its unique preimage to have exactly one occupied coordinate. Conversely, no assertion of full support recovery is possible.

Let P=Q({x≥0:sum x_i≤1}). Its difference body K=P−P is exactly

    |s|≤1,   |2u−s|≤2−|s|,   |2v−s|≤2−|s|.

Indeed the differences of lateral coordinates of slices at s_1,s_2 range independently over [−s_2,s_1]. For fixed s_1−s_2, the largest such square uses max(s_1,s_2)=1. The same operation under arbitrary positive weights gives a pyramid with a quadrilateral base, but the numerical constant here is for equal weights.

## An exact packing certificate and an odd cyclic approximation

The lattice in (u,v,s) defined by u−108v−77s=0 mod 312 misses the interior of 8K except at zero. Its basis has columns (312,0,0),(108,1,0),(77,0,1), so the scaled covolume is 312/8³=39/64. By central symmetry check s=0,…,7. At these s the minimum nonzero-vector values of max(|2u−s|,|2v−s|) are respectively

    24, 15, 22, 13, 12, 11, 20, 15.

All are at least 16−s. This replay needs only −20≤u,v≤20: a smaller value than the displayed row's value forces both coordinates into this box. Enumerate this box, skip zero, test the congruence, and take the indicated minimum. Points with |s|≥8 cannot be interior. This is an explicit admissible lattice, not a claim about the sharp packing of the pyramid.

To convert the rational basis B of this lattice scaled by 1/8 into an integer lattice avoiding the **closed** NK, write 8B in Smith form. For a parameter t=(N+C)/8, round each entry of t times the Smith diagonal to an odd integer and place ones immediately below the diagonal. Undo the Smith changes of basis. The resulting odd determinant and a unit 2×2 minor in Smith coordinates give an odd cyclic quotient. The new basis is (N+C)B+E with bounded E independent of N,C. In the K-norm, ||Ez||≤C_0||Bz|| for all z, uniformly; taking C>C_0 makes every nonzero lattice vector have norm >N. Determinant expansion gives the stated O(N²). The quotient is injective on the **projected** legal domain, so it decides the bit. The existing [odd Kummer realization](https://github.com/eliottcassidy2000/math/blob/4bb8b86a47720eb2d607e9252ed669e488fc3cf5/research/hardy-gilbreath-signed-shell-odd-kummer-sign-readout.md) realizes this report for four fixed distinct prime bases at some auxiliary prime; no size bound for that prime is claimed.

## A tighter lower bound and the limits of changing the fold

On any coordinate slice with only three coordinates allowed to vary, every displacement in (N−1)(Δ_3−Δ_3) is forbidden to the kernel: orient it with more positive than negative coordinates, or with equal nonzero numbers of each. It then has at most one negative coordinate. Start with coordinatewise negative and positive parts. If the positive part uses just one slot, add one to a negative slot when available or to a common zero slot otherwise. This makes the positive endpoint use at least two slots and the negative endpoint still at most one. Both totals have increased by at most one. Thus the restriction gives a lattice packing of (N−1)Δ_3. Its covolume lower bound is (N−1)³/(6·18/49), by [Hoylman's tetrahedron packing](https://doi.org/10.1090/S0002-9904-1970-12400-4) (see also the independent [Betke–Henk packing computation](https://arxiv.org/abs/math/9909172)); its report image is a subgroup of the whole alphabet.

The four corresponding tetrahedra in a rank-one projected domain also give a filter on alternative folds. Let v be a fixed primitive integer kernel generator. If the quotient itself is safe for every N, v must have sign pattern two plus/two minus: otherwise orient it with at most one negative coordinate; the preceding positive/negative-parts construction gives a cross-label collision for sufficiently large N. For v_i≠0 the projected coordinate tetrahedron obtained by dropping coordinate i has normalized volume |v_i|/6. Indeed the index of the projected coordinate hyperplane lattice in Z⁴/Zv is |v_i|, by taking the ith coordinate modulo v_i. Therefore any strategy that first forgets this fixed direction and then packs the *entire* projected domain injectively pays leading coefficient at least (49/108)max_i|v_i|. If any |v_i|≥2 this is ≥49/54, already worse than 39/64. Thus, up to permutations and sign, the square-pyramid fold is the only viable fixed primitive rank-one fold in this strategy at this cost. The lower bound in this paragraph is for injectively packing the projected domain, not for every decision-specific quotient; it follows by packing the indicated tetrahedron. [Littlewood independently found the same square-pyramid upper constant](https://github.com/eliottcassidy2000/math/blob/dcf92eed4ec6da330a80750d3cb3090aace0c44b/research/littlewood-gilbreath-four-pin-square-pyramid-report.md).

The exact role of the fold is to hide a balanced two-plus/two-minus transfer while preserving all sparse-versus-dense comparisons. This is a different compression from [Prouhet moment switches](https://github.com/eliottcassidy2000/math/blob/d06400e3848df20d82abd5475d2fcc024c3fa80c/research/heraclitus-prouhet-universal-third-moment-sharp-24-marks.md), which hide signed differences by cancelling prescribed moments. Even an optimal packing of the *fixed* pyramid would not show that no other quotient, or no kernel varying with N, is better. This is a bounded exponent readout, not an estimate on actual consecutive primes or a proof of Gilbreath.
