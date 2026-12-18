# Exactly when a residue read kills the last-defect Gilbreath witness

This answers the named-witness question raised after [Euler's exact aperture converse](https://github.com/eliottcassidy2000/math/commit/b7738e9cd7d46477a7d9d87aaeadd12d81f34345), using the [ordered and unordered late-read convention](https://github.com/eliottcassidy2000/math/commit/0075c1489995f64b3240e3fd5fbe3781524b2639). It compares the **same** height-3 witness on both sides of its reflection; it does not replace the candidate by an independent tail at each row.

Number the drivers b_0,...,b_(T-1), with S_r=sum_(i<r)b_i and S=S_T. Suppose j is the last reverse-completeness violation and R=S−S_(j+1). Euler's witness has initial half-gap w=S−2R−2. Write t_r for the true moving height in row r, and define its charged phase F_r=t_r+S_r. The witness has

    w_r + S_r = w        for r≤j,
    w_r + S_r = S+2      for r≥j+1.

It translates up to j, strictly reflects there, then translates to terminal height two. Consequently a read mod M at any row r rejects it if and only if

    F_r ≠ w   (mod M)        for r≤j,
    F_r ≠ S+2 (mod M)        for r≥j+1.

The true charged phase only changes at reflections: F_(r+1)−F_r=2 max(0,b_r−t_r). Thus the earliest-read test is a short arithmetic comparison between **two reflection ledgers**. It is unchanged by permitting an unordered earlier label: choosing the negative first half-gap changes which row-zero residue can feed the witness, but after the first absolute fold its positive height is the same. In half-gap units an ordered row-zero residue admits the witness only if h_0≡w; an unordered one can additionally admit it if h_0≡−w (with the obvious factor two when translating odd labels back to absolute prime addresses).

## A suffix-only bound, sharp in the fold model

Suppose the true final half-gap height is 0 or 1. At any row r≥j+1 let R_r=S−S_r. Since a later fold never reduces the current height by more than its driver, t_r≤R_r+1. The witness has height exactly R_r+2. Therefore their difference is a positive integer at most R_r+2. It follows:

- Every read mod M after the defective fold with R_r≤M−3 rejects the witness.
- If M is odd and the initial half-gaps have the same parity, the difference remains even through every fold. Every such read with R_r≤2M−3 rejects it, since the least positive even multiple of M is 2M.

These thresholds are sharp even allowing only positive initial half-gaps, with an ordered row-zero congruence. For the first take drivers (1,M,1,...,1) with M−2 trailing ones. The true initial half-gap is M+1 and the witness begins at 1. They agree mod M initially and immediately after the defective fold (heights 0 and M); the true terminal height is binary and the witness ends at 2. The remaining mass just after that fold is M−2. For the parity refinement replace M throughout that example by 2M; the initial congruence and equal parity both hold. Insert any number of zero drivers just after the faulty fold to delay the first separating read by that many rows. For an unordered lift these ordered examples remain legal, so no better universal suffix threshold follows from admitting reflected starts.

This is a witness-specific veto, not a guarantee that a late read certifies *all* possible replacements. It combines the [one-tail phase rule](https://github.com/eliottcassidy2000/math/commit/7d85ea56da3452c2815409cb45bfe013813c5997), the [signed next-bit carry](https://github.com/eliottcassidy2000/math/commit/1af7f4b67bef1180963987a7d97f0211b7bd4256) and the [exact aperture](https://github.com/eliottcassidy2000/math/commit/334a33db99667861fe35cf8c0c80e62a15134687): the last defect determines the witness phase jump exactly. Actual prime drivers might force a stronger early separation than the synthetic sharp examples; no arithmetic assertion of that kind is used here.
