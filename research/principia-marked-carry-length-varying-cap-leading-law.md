# The cubic constant as a function of the digit cap

The [sharp critical-cap law](https://github.com/eliottcassidy2000/math/blob/61e091afffd359a9994aa83535e74690be89e4fd/research/principia-critical-carry-sharp-cubic-leading-constant.md) also determines the leading length when more digit capacity is available. Fix r Hasse marks, the same terminal carry b=17^r, and an integer digit cap D_r=17b+E_r. Suppose E_r≥65 and log(E_r)/r→γ with 0≤γ<log 17. Then the minimum length L_E(r) satisfies

    L_E(r)/r³ → 4(log 17−γ)/(π² log(81/64)).

This is in the unrestricted signed-word model. With an even cap it corresponds directly to an allowed moment D_r/2; for any cap with E_r=o(b), a nonzero terminal carry at this mark depth must be ±b, since its absolute value is at most floor(D_r/17) and it is divisible by b.

Let k=81/64, Y=D_r/17, and define s_r=log_k(b/E_r). In the reverse carry convention e_j=81 y_j−64 y_(j+1), y_0=b, y_L=0, the geometric bound gives |y_j|≤Y. Also

    0≤Y−y_j≤(E_r/17)k^j,
    0≤D_r−e_j≤81(E_r/17)k^j.

Summing through floor(s_r) is O(b). Therefore Gauss's summed-deficit version of the Chebyshev cut argument gives

    (L_E−1)(1−cos(π/(r+1)))/2 ≥ s_r−O(1).

The constants in the deficit and quadrature bounds do not depend on E_r. For the test argument, the finite cubic lower bound at this varying cap also follows by the squared Fejér proof with a prefix of any fixed length κr for κ<(log17−γ)/log k: its digits are uniformly (1−o(1))D_r there. Thus the gain of a fixed number of sites extending beyond the Chebyshev cut is available as in the critical-cap proof, and yields the displayed quantitative lower bound.

For the upper bound use the matching-leading-constant construction with the same full Hasse jet and integer ramp, but stop its ramp at cap D_r. Before the first zero, the deficit d_j=b−y_j obeys

    d_(j+1) = floor(k d_j + E_r/64)
             ≥ k d_j + (E_r−64)/64.

Until clamping, this gives d_j≥((E_r−64)/17)(k^j−1). Since E_r≥65, E_r/(E_r−64)≤65; the first zero is thus at s≤s_r+O(1). The ramp deficit sum over j<s is O(b), because d_j grows at least geometrically and d_(s−1)<b. All these estimates are uniform in E_r. The exterior moment functional depends on b and k but not on the new cap. Consequently the full strict Chebyshev support argument, moving average and quotient rounding in the linked proof apply for every cubic coefficient C>4(log17−γ)/(π² log k), using s/N≤(1−η)x_1 there. Their tail still fits even the digit cap 17b+65 once the ramp is over, so the larger cap does not create a new rounding constraint. Taking C down to the threshold proves the law.

Archive connections: the [reset-two debt families](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/reset_two_debt_families_20261004.md) suggest varying the additive allowance while retaining the actual starting condition; the [square-sum eight-phase closure](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/square_sum_15_eight_phase_clock_and_two_pell_closures_20261209.md) suggests tracking the first physical exit rather than merely a phase return; the [5/11/15/33 relay comparison](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/five_eleven_fifteen_thirtythree_frobenius_and_relays_20261208.md) suggests distinguishing changes to the transport from changes to the named forcing data. Here the ramp changes, but the exterior functional and its integral jet do not. This is not a result about the pinned phase.
