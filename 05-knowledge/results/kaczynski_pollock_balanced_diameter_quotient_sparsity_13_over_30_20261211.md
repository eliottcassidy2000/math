# The balanced Pollock diameter exclusion reaches exponent 13/30

2026-12-11. In [Shannon's near-minimum diameter result](shannon_pollock_balanced_diameter_two_cluster_divisor_sparsity_20261211.md), the divisor is the center m. A second count uses the complementary divisor tau=|B+1|/m and centers the two clusters at their barycenters. In the same bank, almost every target has **no** five-positive-term witness with diameter at most

    sqrt(5(m+2d)/6) + Y^(13/30-eta)

for every fixed 0<eta<13/30. This improves 7/18, but only excludes a range of witness diameters; it proves neither coverage nor a general Pollock counterexample.

## Trade the diameter for its complementary-divisor residual

Use Shannon's notation and inherit the two-cluster stability and the O_epsilon(Y^(13/9+epsilon)) count for the sum-zero leaf. On the remaining sum-minus-one leaf, m is of size Y, d of size Y^(2/3), A=m+2d+O(sqrt Y), B of size Y^(3/2), and the endpoint groups have sizes l,u in {2,3}, l+u=5. Set H to the allowed excess above the variance diameter and `h=H+1`. Write Delta for the difference of the upper and lower barycenters, and let S_2,S_3 be the sums of the within-cluster centered squares and cubes. Since each cluster has diameter O(h), those are O(h²),O(h³). The global mean is -1/5, so expanding around the two barycenters gives

    A = (6/5)Delta² + O(h²+1),
    B = (lu(l-u)/25)Delta³ + O(Delta² + Delta h² + h³).

The leading cubic coefficient is ±6/25. Thus, for the positive integer tau=|B+1|/m,

    tau = Delta/5 + O(Y^(1/6) + h²/sqrt Y + 1).           (1)

Indeed replacing m by A in the quotient costs at most O(Y^(1/6)), and the two leading moments divide to Delta/5; the centered cubic error costs O(1+h²/sqrt Y) as h=o(sqrt Y).

Hold fixed the three internal endpoint gaps. The difference W-Delta is a known rational combination of them, and 6Delta is integral. Record the signed residual e=6Delta-30tau in place of W. By (1) it has

    O(Z) options,       Z=1+Y^(1/6)+h²/sqrt Y.

Once the gaps, l,u and e are fixed, the virtual width W'=W-5tau is fixed. The virtual offsets are also integral: subtracting 5tau from W, while preserving sum -1 and the gaps, adds u tau to every lower offset and subtracts l tau from every upper offset. If B' is the cubic sum of the virtual offsets, then

    tau divides B'+1

because tau divides B+1 and these offset changes are multiples of tau. When B'+1 is nonzero, the divisor bound gives O_epsilon(Y^epsilon) choices of tau. It recovers W and all offsets, hence m=|B+1|/tau and at most one d. This counts O_epsilon(Y^epsilon h³ Z) targets outside the virtual-zero branch.

## The virtual-zero branch is paired, and vanishes at prime centers

Every virtual offset is O(h+Y^(1/6)). If B'=-1, the virtual offsets have sum and cube sum both -1. The number of such five-tuples in a box of radius K is O_epsilon(K^(2+epsilon)). To see this, fix two offsets, leaving a prescribed sum S and cubic sum T for the other three x,y,z. Then

    (x+y)(y+z)(z+x) = (S³-T)/3.

A nonzero product gives a divisor-count bound, and its three factors recover the triple. A zero product gives an opposite pair; the remaining triple has sum and cube sum both -1 and so itself has an opposite pair by the same identity. Thus the only zero-product families have two opposite pairs and -1. Assigning the five offsets to the clusters costs only a constant number of choices; each such marked virtual tuple allows O(sqrt Y) values of tau.

This branch is excluded altogether when 3 does not divide m, in particular for prime centers m>3. Indeed write the actual offsets as r_i=r'_i+c_i tau with c_i=-u or l according to cluster. In (B-B')/tau every term is divisible by 3: the mixed terms have the binomial factor 3, and sum c_i³=5lu(l-u)=±30. Thus if B'=-1 then m=|B+1|/tau is divisible by 3. This extends [Euler's affine-shape obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796982687055449) to all witnesses whose complementary-divisor virtual cubic vanishes, with no affine parametrization assumed.

Combining the branches gives the uniform upper count

    O_epsilon(Y^epsilon h³(1+Y^(1/6)+h²/sqrt Y)
              + Y^(1/2+epsilon)(h+Y^(1/6))²
              + Y^(13/9+epsilon)).

For h comparable to Y^(13/30-eta) the potentially critical term is h^5/sqrt Y, of order Y^(5/3-5 eta). The others are also o(Y^(5/3)) for small enough epsilon. The density statement follows in the same bank and its positive-density primitive subfamily. For smaller H it follows by monotonicity.

Archive prompts: [symmetric Fermat triple traces](https://github.com/eliottcassidy2000/math/blob/d55ef78d65d9741a2de3f5b697af554dfabb818d/05-knowledge/results/fermat_gap_symmetric_triples_split_trace_weil_20261210.md) suggested using moments after centering each block separately; [Paley prime-power markers](https://github.com/eliottcassidy2000/math/blob/6738367b948f40a69532c31cc031d21ba5e76397/05-knowledge/results/paley_prime_power_markers_20261021/session24-paley-powers/RESULT.md) suggested peeling a divisible branch before counting generic charts; [switched small-sphere divisor discrepancy](https://github.com/eliottcassidy2000/math/blob/4f65a8436eb6ff6ce2ae3e11c081ef3e1ea3cf29/05-knowledge/results/shannon_switched_tournament_small_spheres_divisor_discrepancy_20261211.md) suggested retaining only the arithmetic residual rather than the full diameter.
