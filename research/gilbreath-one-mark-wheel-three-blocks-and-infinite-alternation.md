# Three adjacent one-mark blocks already force the indefinitely alternating wheel threshold

For the [one-mark Gilbreath wheel](https://github.com/eliottcassidy2000/math/blob/9b9c32e621e75df7f6f84686b70e02d308cf8aad/research/gilbreath-one-mark-wheel-adjacent-letters-exact-boundary-cost.md), take two distinct letter residues A,B, a common period length R≥2, k≥2 repeated periods per letter, and the same placement of one mark. The filler is a unit mod the odd prime p. The starting residue and marked residues may be chosen. Then the following are equivalent:

1. Three adjacent blocks A,B,A can avoid the forbidden residue.
2. Indefinitely many alternating blocks A,B,A,B,… can avoid it.
3. **R+k≤p−1.**

For R≥3 this adds exactly one address to the two-adjacent-block threshold. For R=2, it adds one to the two-block threshold as well. For dyadic R and k, the oddness of p makes the two arithmetic cutoffs equivalent when R≥4: two satisfiable adjacent blocks imply the existence of an indefinite alternating realization, but possibly with different letter residues.

## Necessity from three blocks

Normalize the filler to 1 and let Δ_A,Δ_B be the net per-period returns. At *each* interface between periods, even across letters, the final filler suffix plus the initial filler prefix makes R−1 consecutive filler gaps. The visited interval is a translate of a fixed R-element interval I, centered in the same convention on the period boundary residue.

If Δ_B is nonzero, the middle letter contributes k+1 intact boundary runs: the two block interfaces and the k−1 internal interfaces. Their centers are consecutive translates by Δ_B. If Δ_B is zero, Δ_A is nonzero because the letters are distinct. The B block now leaves the boundary residue unchanged, and the two A blocks together provide intact boundary centers at h Δ_A for 1≤h≤2k−1, after subtracting the initial origin. There are at least k+1 such consecutive centers because k≥2. In either case the translated intervals cover at least min(p,R+k) residues, by repeatedly adding an interval of k consecutive unit steps to the set of centers, or by Cauchy–Davenport on the interval and the center set. Thus avoiding one residue requires R+k≤p−1.

## The indefinite witness

Choose Δ_A=1 and Δ_B=−1, by setting the marked gaps to 2−R and −R respectively. Choose the same mark position in both letters. All boundary centers of the indefinite run stay in the integer interval [0,k]: within one letter they climb from 0 to k in steps of one, and within the next they return to zero. All addresses in a period belong to its two boundary-run intervals, one covering the prefix and one the suffix. The entire indefinitely alternating run therefore stays in the interval I+[0,k], of length R+k. When this is at most p−1, place the start so that the forbidden residue lies outside. Modular increments can be replaced by positive representatives; exact occurrence as a block of consecutive primes is not claimed.

As a minimal difference example, let R=3,k=2,p=5. A pair of adjacent letters is possible at the two-block cutoff, but A,B,A is impossible. For dyadic R=2,k=2,p=5, an indefinite alternating run is already possible (R+k=4).
