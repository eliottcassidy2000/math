# The exact inverse Collatz address clock and its Witt distinction

The [pinned Collatz density proof](https://github.com/anotb/collatz-density-local/blob/11411b546e6fe269463730e0ff381ae435297b89/Level/Count/Tree/TreeCut.lean) uses genuine finite traces and an antichain. The following elementary reconstruction prices precision inside an individual trace. It yields neither a new density estimate nor the existence of a good inverse path for every seed.

For a prescribed word a=(a₁,…,a_m) of positive Syracuse valuations, read it backward from an odd seed x:
    y_j=(2^a_j y_(j−1)−1)/3,  y₀=x.
Put E_j=Σ_{i≤j}a_i, C₀=0, and C_j=2^a_j C_(j−1)+3^(j−1). Then the j-th numerator is 2^E_j x−C_j. Write E=E_m, C=C_m.

**Cylinder and precision.** The branch is admissible exactly when 2^E x≡C mod 3^m. The terminal congruence reduces to every prefix congruence: the final numerator is the prefix numerator times a power of two, minus a multiple of 3^j. For positive odd x, integral intermediate values stay positive and odd. In that case 3y_j+1=2^a_j y_(j−1), so the forward valuation is exactly a_j, not merely at least a_j. The admissible odd seeds form a single progression modulo 2·3^m, and are 3-adic units. To reconstruct the output modulo 3^d, the exact input depth is m+d (for d≥1): changing an odd seed by 2·3^k with k≥m changes the output by 2^(E+1)3^(k−m). Thus every less precise input depth fails on a pair of positive seeds. This is a sharp **precision loss of m**, even for a fixed branch.

**Two readings certify an entire return.** For same-length words (E,C) and (E′,C′) with the same admissible residue cylinder, let x₀ be one positive odd seed in it. Their terminal maps agree modulo 3^d on the entire cylinder iff
    2^E ≡ 2^E′ mod 3^d
    (2^E−2^E′)x₀ ≡ C−C′ mod 3^(m+d).
Indeed x=x₀+2·3^m z gives affine maps with slope 2^(E+1) in the free coordinate z. The two conditions can equivalently be tested by reading the two seeds x₀ and x₀+2·3^m. This compares their joint affine maps, not output histograms. The common cylinder hypothesis cannot be dropped.

**Sharp independent exponent clock.** With terminal precision d, reducing each prescribed exponent independently modulo 2·3^(m+d−1) preserves the whole admissible cylinder and the terminal map, if residues are replaced by positive exponents. This is the order of 2 modulo 3^(m+d): 2²=1+3 has exact order 3^(m+d−1), by binomial valuation induction. No uniformly smaller one-coordinate period is possible already for changes in a₁. Such a change leaves C fixed, while every admissible x is a unit at 3; equality on one seed forces the full order. This does not rule out smaller *coupled* changes; the two-read test detects them exactly.

**Literal trace higher than low jets.** The integer mark (m,E,C) determines the full valuation word. For j≥2, v₂(C_j−3^(j−1))=a_j since C_(j−1) is odd. Peel back one digit at a time; E then supplies a₁. For example, the words (1,1) and (5,2) have the same cylinder x≡8 mod 9 on odd seeds. At x=17 their outputs 7 and 241 agree mod 3. At the next seed x=35, their outputs 15 and 497 differ mod 3, so the first read misses the slope.

The companion [rational-abc Witt note](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ab1297e4d106f628b5cb6ffd45d4302b882e10e0/notes/rational_abc_witt_finite_exponent_clock_20261215.md) has a fixed finite precision once a weight cutoff has been chosen. Here the necessary exponent period grows with inverse depth because of actual division by 3 at every step. The common language is a marked power acting at a specified precision; the opposite behaviors show why one cannot simply transplant the clock, or promote either local action to absolute transport.

[Replay](./collatz_inverse_address_precision_replay_20261215.js).
