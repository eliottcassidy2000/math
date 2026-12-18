# A Mersenne clock's endpoint defect and exact one-slip cost

Let N=2^m−1 with m≥3, d_i=2^i, and work on the unit doubling clock in Z/N. In each pair layer prescribe precisely one missing pair, from h_i−d_i to h_i, without assuming the holes meet. Extend the [half-open interval inversion](https://github.com/eliottcassidy2000/math/blob/943903ca8541cafc2fcfad46ebd7623aa7b8702f/research/cauchy-odd-mersenne-every-rainbow-leave-cyclic-interval-proof.md) by retaining the endpoint defect D: the vertices incident to an odd number of missing pairs.

* For odd m there is a unique signed rational fill, always half-integral. It is integral exactly when D is empty, and then is binary.
* For even m there is no signed real fill for **any** one-hole-per-layer placement, whether the holes are known to join or not.
* For odd m and exactly two endpoint defects at separation δ, the total number of nonintegral coefficients across all layers has an exact binary autocorrelation formula. Its minimum is 2(N−1), attained precisely when δ≡±2^j mod N.
* For unrestricted integer demands, the full incidence cokernel is (Z/2)^(N−2) ⊕ Z/[2(N+2)] at odd m; at even m it is free of rank N−1.

## Endpoint marks and integrality

Use the source's shifted unknowns G_i and rotation convention: the chart at layer i scales positions by d_i^(-1) and the return solves for G_(i−1). Let I_ij be the list of sites h_j−k d_i for 0≤k<2^((j−i) mod m). Set S_i to the alternating sum of the I_ij indicators, using parity of (j−i) mod m. The interval-inversion proof applies before assuming any partition. At odd m the input has constant part (N+2)/3 and correction −S_i, and summing the return equation gives sum G_(i−1)=(N−1)/3. Consequently

    2 G_(i−1) = 1 − S_i.

Let H_i be the mod-2 reduction of 2 G_(i−1), the indicator of its nonintegral coordinates. It has even weight since sum 2G_(i−1)=2(N−1)/3. Over F2 the operator 1+T^(d_i) on I_ij cancels its interior, leaving its endpoints h_j and h_j−d_j. Hence

    (1+T^(d_i)) H_i = D.

Since d_i is a unit, the derivative kernel consists only of constants; since N is odd, exactly one primitive of D has even weight. In particular integrality is equivalent to D=0. The actual incidence also propagates H cyclically by adjacent XOR (Rule 90 after recentering), but the geometric endpoint equation says exactly which vector is propagated. This is a finite linear analogue of the binary Gilbreath register, not a transfer to prime-gap heights.

If D=0, the nonempty undirected hole graph is Eulerian and contains a simple cycle. In a cycle the signed sum of a subset of distinct powers d_i is 0 mod N. Such an integer sum cannot be zero (its largest power outweighs all smaller ones). To attain ±N it must use all m powers with all signs the same. Thus the cycle uses all edges and is rainbow and coherently directed. The cited binary construction applies.

For even m the return map is −J. A real fill requires its integral input to be constant, so its difference mod 2 by one site is zero; differentiating the interval indicators gives D=0. Therefore the holes form a directed rainbow, for which the disjoint interval partition gives two different signed values. Contradiction.

## Two endpoints

Write r_i for the representative of δ/d_i in {1,…,N−1}. The two primitives are complementary arcs of weights r_i and N−r_i. The nonintegral count in the i-th chart is the even one. Since reducing by N rotates the m binary digits, let b=(b_0,…,b_(m−1)) be the m-bit word of δ, and c_j the Hamming distance from b to its cyclic shift by j. The even representative is the rotated word itself when its low bit is zero, and its bitwise complement otherwise. Summing over rotations prices a disagreeing bit j at 2^j, so the exact total is

    sum_(j=1)^(m−1) 2^j c_j.

If b is aperiodic every c_j≥2, giving 2(N−1). Equality needs c_j=2 for every j≠0, and, with w the weight of b, the sum over shifts is 2w(m−w); thus w=1 or m−1. Conversely these words give equality. If b has least period k<m, then k divides m, k≥2 and c_(m−1)≥2m/k≥4 from repetition. That term alone exceeds 2(N−1). The bound is physically attained: starting from any directed rainbow, move its unit hole forward one site. The defect pair is then separated by 2.

## Cokernel and archive crossings

Block elimination of the original incidence equations uses the identity coefficient of G_(i−1), leaving m−1 blocks of size N that are identities plus the return operator. For odd m, write the quotient of 2I+J on generators e_0,…,e_(N−1), and replace e_i for i>0 by e_0+f_i. The relations become 2f_i=0 and (N+2)e_0+sum f_i=0. Eliminate one f_i to give the asserted Smith group. For even m, −J is a primitive rank-one map. The cokernel prices general prescribed demands; D is a sufficient integral test only on the one-hole slice.

Three earlier mechanisms suggest distinct checks. The [period-versus-cokernel card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) asks to separate exact integral return from a residue alias; here the auxiliary order N+2 is invisible to the mod-2 endpoint test for arbitrary demands. The [local-rule winding ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) keeps winding and update phase separate; here the largest-power argument forces one full directed winding rather than assuming it. The [marked cut register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-register-cross-topic-index.md) retains endpoints: an XOR boundary fixes an even primitive only after naming the step in its layer. The two-endpoint autocorrelation records the resulting change of cost across charts.

Exact replay: all 343 hole assignments for m=3 (14 integral), plus 75 deterministic assignments at each of m=5,7,9, checked the full incidence and the endpoint equation in every layer. All nonzero separations at m=3,5,7,9 give respective minimum costs 12, 60, 252, 1020 and exactly 2m minimizing separations. The arguments are not bounded by the replay.
