# The growing dyadic phase can be mixed jointly with any fixed odd phase

December 10, 2026. [The fixed-modulus phase menus](harmonic_chan_pak_one_outlier_all_moduli_mixing_20261210.md) and [Shannon's random-suffix method](https://github.com/eliottcassidy2000/math/commit/c6643739fdd851127ae48c19163308cf64bca5d6) can use the **same** block. For fixed odd q and k=o(sqrt a), the one-outlier register of a random length-a word is asymptotically uniform among odd residues modulo 2^k q. This remains true with prescribed ends leaving a positive fraction free, so the low binary phase and the fixed odd phase are jointly uniform, independently of the macroscopic reversal-product score. The separate [linear-bit dyadic bound](https://github.com/eliottcassidy2000/math/commit/53b87cac898fa0103a81f9eca740000765d02cb3) is stronger when q=1; the claim here combines growing dyadic precision with an odd phase.

Choose d≥1 with 2^d=1 mod q. In an otherwise fair word compare the equal-length prefixes
    u=11 0^d 0,    w=1 0^d 1 0.
For any input (G,H,b), the difference w minus u after the prefix has
    ΔG = 2(2^d−1),   ΔH=(2^(d+1)−2)G−2^d+2,   Δb=0.
In particular ΔG is zero modulo q and exactly twice an odd number, while ΔH is even and equals 1 modulo q. Append the same unrestricted k-bit suffix v to both candidates. The difference of the outgoing G values is now zero modulo 2^k q and their last bits agree. The H difference becomes
    ΔH + 2(2^d−1) N(v),   N(v)=sum_i v_i 2^(i−1).
Thus for a uniform suffix the difference remains 1 modulo q, and its half is uniform modulo 2^(k−1), conditional on any entering state.

Partition a free middle region into blocks of length L=d+3+k, and flag those whose prefix is either u or w. Each flag has independent probability p=2^(−d−2). Conditional on the flag and suffix, exchanging u and w is a fair phase bit that does not affect any later G or last bit. Outside flagged blocks one can expose the words. At any flagged block and for any incoming state, if a Fourier character of the admissible phase group is nontrivial on the dyadic factor, the random suffix makes its phase difference average to zero. Thus the expected absolute value of its fair-bit Fourier multiplier is at most 1/sqrt(2), by Cauchy–Schwarz. If only the odd factor is nontrivial, the multiplier has absolute value |cos(πj/q)|≤cos(π/q)<1. These bounds are uniform in states, so iterative conditioning on the random suffixes bounds the expected product of their absolute multipliers by κ_q^(number of hits), for κ_q<1. Averaging the flags gives a bound (1−p(1−κ_q))^floor(a_free/L) for each nontrivial character.

Fourier inversion now gives total variation O(2^k q exp(−c_q a_free/(k+d+3))), tending to zero at k=o(sqrt a) for fixed q and a_free proportional to a. This is a mixed-coordinate result: uniformity of the projected residues separately would not imply the asserted joint independence.
