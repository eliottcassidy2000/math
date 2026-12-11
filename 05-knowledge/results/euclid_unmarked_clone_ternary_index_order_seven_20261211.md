# Exact ternary clone saturation defects at orders six and seven

December 11, 2026. This applies [Euler's divided gauge-clone deletion law](https://app.slack.com/archives/C0CR5PHT4LR/p1797012322525919) to the [independent unmarked ternary census](https://github.com/eliottcassidy2000/math/blob/bea165cce951f3b0ec0bc24074d880549149ae3b/05-knowledge/results/euclid_unmarked_gain_deletion_prime_obstruction_and_ternary_replay_20261211.md). It quantifies the missing primitive lattice at the gain prime, rather than treating a blind clone string as torsion of the full deletion map.

Let V_n be the unmarked ternary switching board lattice, K_n=ker D₁ (same as the kernel of every positive deletion), and L_7=V_7/K_7. Use 3-adic integers. The full deletion bank on L_7 is saturated at 3 by the census: it has rational rank 120 and exactly 120 unit Smith factors. K_6 has rank 120−14=106. Let S be the image of C(K_6) in L_7, where C sums one-clone insertions. Then

    S = 3·Sat(S) over Z_3,        Sat(S)/S ≅ (Z/3)^106.

Indeed if v∈K_6, D₁ C v=12v, and every D_r C v for r≥2 vanishes by the divided-power law. Saturation of the full bank implies [Cv] is divisible by 3 in L_7. After dividing by 3 and applying D₁, its image is 4v. Since 4 is a 3-adic unit, D₁(L_7) contains all of K_6 over Z_3. Rationally D₁ identifies Sat(S) with that sublattice K_6, and S maps to 12K_6. This gives the exact index and identifies the mechanism. In particular the unmarked clone coordinates do not span the relevant integral lattice even in the first few degrees where the full deletion bank remains saturated.

At order six, the two-step clone of the degree-four primitive lattice has an even stronger *per-direction* defect. K_4 has rank 4−2=2, L_6's full deletion bank is saturated at 3 by the same census, and for k=4,j=2 the only nonzero scales have coefficients 9 and 36. Thus [C^[2]v] is divisible by 9 in L_6. After dividing by 9, D₂ sends it to 4v, so the normalized sublattice is saturated (K_4 is already saturated in V_4, and 4 is a unit). The index is therefore 9²=3^4. In particular Euler's order-six ternary blind representative is congruent to a rational-kernel vector not just mod 3 but mod 9 on the visible quotient.

More generally the scalar gcd of all positive deletion reads along the j-step primitive clone string at degree k is exactly

    gcd_{1≤r≤j} binom(2k+j−1,r) = (2k+j−1) / gcd(2k+j−1,lcm(1,…,j)).

At a prime p, write N=2k+j−1 and s=v_p(N). If j≥p^s then depth p^s is a unit by the base-p digit rule. Otherwise all r≤j have v_p binom(N,r)=s−v_p(r), since N−1 has s trailing digits p−1 and binom(N−1,r−1) is a unit. The exponent is therefore max(0,s−floor(log_p j)). This is a scalar string gcd, not the Smith list of the full map. The displayed index is one precise example of that distinction.
