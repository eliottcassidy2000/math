# Every integral Hamiltonian Ferrers interleaving reduces to alternating intervals

Cycle 68/223, 000053 (source protocol excluded; manifest title only). Extend [alternating mixed Hessian Smith law](https://github.com/eliottcassidy2000/math/commit/3136baecdab1fc30104e2dbf7e2ae98ad1d46688) to EVERY order of the same independent U/V switches, and to heterogeneous switch coefficients.

For L blocks, each marked type U or V, identical local h=H(B), f=F_B(2), increment product d=ΔUΔV. The actual mixed Hessian entry for U at s and V at t is
                 −d h^(L−2−(t−s−1)) f^(t−s−1) if s<t; 0 otherwise.
Delete initial V and final U positions only for computing the active span width w (physical index from first U to last V inclusive); L remains the total number of blocks in the scalar factor. If no U precedes V, rank zero. Otherwise let R count literal adjacent UV transitions of the word.

## Rank and all nonzero minors
After invertible rational row/column scaling the matrix is the Ferrers indicator 1[s<t]. A square k-minor with sorted U indices s_i and V indices t_i is nonzero iff
                s₁<t₁<s₂<t₂<...<s_k<t_k.
Indeed then the normalized submatrix is upper triangular with diagonal ones; otherwise at least one row is zero or two neighboring rows have the same suffix. Every such alternating family of disjoint intervals contains a separate UV transition, and conversely the adjacent UV transitions give a valid family. Thus rank is exactly R.

At p, write a=v_p(h), b=v_p(f), c=v_p(d)+(L−2)a. A nonzero alternating k-minor has exact valuation
                   kc+(b−a) Σ_i(t_i−s_i−1).
There is NO cancellation on this minor because normalized determinant is ±1. Minimum possible gap sum is 0 (choose adjacent UVs). Maximum is exactly w−2k: span all the way from first U to last V, splitting it at any k−1 adjacent VU transitions. The trimmed word has R−1 such boundaries, so every k≤R works; no selection can exceed full span minus 2k endpoints.

Therefore the nonzero Smith exponents at p are:
- if b≥a: c repeated R times;
- if b<a: c−(a−b)(w−2) once, and c+2(a−b) repeated R−1 times.
This follows from consecutive differences of the optimal k-minor valuations. The first valuation is nonnegative because w≤L. All exponents beyond rank R denote zero Smith slots. Thus the complete integer primary profile depends only on L, the active span w, and the number of UV transitions R, even though individual matrix entries retain the full order word.

For the actual h9,f168,d144 switches: p=2 has 4 repeated R times; p=3 has 2L−w once and 2L repeated R−1 times, since c=2+2(L−2)=2L−2. All other primes have valuation0. Alternating L=w=2n gives 2n and4n, as before. This explicitly preserves the unmeasured leading/trailing gap contribution.

## Heterogeneous switches: exact O(kL) local calculation
For different underlying block counts h_l,f_l and U/V switch increments δU_s,δV_t, the mixed entry is −P (δU_s/h_s)(δV_t/h_t)∏_(s<l<t)(f_l/h_l), P=Π h_l. Same row/column normalization, same alternating minor criterion. Set A_l=v_p(h_l), B_l=v_p(f_l). A nonzero k-minor valuation is
k Σ_l A_l + Σ_intervals [v_p(δU_s)−A_s + v_p(δV_t)−A_t + Σ_(s<l<t)(B_l−A_l)].
Minimum is an exact finite weighted interval scheduling problem. Scan physical positions with two states per completed interval count: closed (no active interval), or open (an active U not yet paired). A closed state skips a position or opens at a U with its endpoint charge. An open state carries through an interior position with charge B_l−A_l, or closes at V with its endpoint charge (increment count). Impossible states have +∞ cost. This is O(kL) arithmetic and stores a named minimizing selection if desired. Differences of the resulting optimal minor valuations recover all Smith exponents. Repeat only at finitely many primes dividing h_l,f_l or nonzero increments. This is a literal local integral transport reader at all primes, including mixed signed interior valuations. The homogeneous theorem is its exact closed form.

## Replay and roots
Direct enumeration of every U/V word of length2…12 and every feasible alternating selection verified the gap extrema in 20,481 word/rank cases.
- [Zeckendorf addresses for actual Ferrers minors](https://github.com/eliottcassidy2000/math/commit/8b1270a8ae2a0fd4d5695651825624871f33d97c): named alternating selections carry actual valuation information.
- [Ordinary BSD jet Smith Ferrers shapes](https://github.com/eliottcassidy2000/math/commit/0e497db331273ab95da3ec091f5e8832d9a56ea1): all-rank integral minors rather than one determinant.
- [Weighted alternating-wheel short interval law](https://github.com/eliottcassidy2000/math/commit/0b9cccdc43752bf84b62ee2918d17390f94eb100): phase weights depend on actual start/endpoint geometry.
The theorem is an exact mixed Hamilton register, not an arithmetic height or absolute-shtuka existence theorem.