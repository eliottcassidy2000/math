# Cap-two Gilbreath collars: exact surviving rank and a dyadic fingerprint

The [cap-two forcing-word test](https://github.com/eliottcassidy2000/math/blob/805d4db42daf93b9d6eadb4ebbe1e63cf515960e/research/gilbreath-cap-two-sharp-all-width-cooling-and-forced-zero-words.md) decides whether a fixed state cools. This note computes the entire linear map’s rank as the unseen initial heights vary. It also refines [parity geodesics](https://github.com/eliottcassidy2000/math/blob/6866e23434888eb88b6c91e46bf79406a430ab32/research/littlewood-gilbreath-rectangle-parity-geodesic-cap.md): surviving paths must be counted modulo two, not merely detected.

Fix a collar of width d, with nonnegative heights at most two, and a binary drive word of length L. The update sweeps left-to-right, replacing each column by the absolute difference of its old height and the newly updated left input. Fix the initial parities p_j, indexing columns 1,…,d. On any chosen set E of even-parity columns let the initial height be 2x_j with independent binary variables x_j; all other heights are fixed to their parity. Use polynomials over F2 and represent the drive by B(z)=sum_{t=1}^L b_t z^(t−1).

**Exact transfer rank.** The map from (x_j) to the final vector of height-two flags has rank
```
r = #{j in E : W_j = B mod z^L},
W_j(z) = sum_{i<j} p_i (1+z)^(i−1).
```
In fact cooling of the full terminal edge is equivalent to x_j=0 at every one of these r indices. If the hidden heights are uniform and independent, the exact cooling probability is 2^(−r). Any zero-error deterministic scheme using arbitrary pooled linear queries requires r reads in the worst case, even adaptively: on the all-zero transcript, fewer than r equations leave a possible noncooling input. Reading the r compatible heights attains the bound. If only selected terminals matter, use the rank of the restricted transfer matrix instead, and query a row basis.

**Proof.** The parity field is fixed. Write a height as p+2h. At a gate where both parent parities are zero, h_out=h_left XOR h_above. At every other gate h_out=0, since a parent with odd parity is exactly one. Thus the high flags form a linear map, with entries equal to parity of the number of directed paths through the open gates (both parent parities zero). For a single initial 2 at j, the cited forcing-word criterion implies that if the drive does not match W_j's prefix, its whole output column in this linear map is zero. If it does match, that 2 remains in position j: its predecessors are binary and give zero output there at each time. Causality means no input at j can affect positions smaller than j. On the surviving index set the matching square minor is therefore triangular with diagonal one, proving the result.

For the formula for W_j, let Y_i(z) record the successive binary outputs of column i starting at time 1, with time 1 as the constant coefficient. The binary recursion gives Y_{i−1}=(1+z)Y_i+p_i. Force Y_{j−1}=0 and substitute backwards to the drive Y_0. This also proves uniqueness of the drive prefix.

**Dyadic fingerprint.** If L is a power of two, (1+z)^L=1 mod z^L. For each j the fingerprint before converting through Pascal is simply
```
c_j(r) = XOR of p_i with i<j and i−1 ≡ r (mod L),  0≤r<L.
```
The map c ↦ Σ c(r)(1+z)^r has triangular matrix with diagonal one. Thus by transforming the drive once (the binary Pascal transform is its own inverse), a left-to-right scan counts the exact rank: toggle a single coordinate at each p_i=1, and count even marked sites visiting the drive's vector. This is a walk on the L-dimensional cube, not an independence assumption on the prime gaps. For a nondyadic L, the same proof reduces mod z^L after using the next power of two: the dyadic register can then be projected onto the L coefficients actually read. For L≥d−1 all surviving sites, if any, lie in one run of initial zeros: equality of two complete W_j’s means no initial 1 between the sites, by independence of the polynomials (1+z)^i in that degree range.

**Where the path bound is strict.** With top row (2x,0) and zero drive for two rows, the next rows are (2x,2x) and (2x,0). There are two zero-charge paths to the lower-right terminal but their high flags cancel. More generally on a completely even collar with zero drive the height-two polynomial of a row is multiplied by (1+z)^(-1) modulo z^d. At L=2^k the transfer is (1+z^L)^(-1), so only source/terminal displacements divisible by L survive. A nonzero path count over the integers need not certify a possible nonbinary output.

**Checks and scope.** A literal absolute-difference replay over widths 1–7, drive lengths 0–7, every initial parity and drive word, and each possible singleton hot position checked 196,095 transfers. Independently checked the dyadic fingerprints against the expanded forcing polynomial at the same scales. All matched. The theorem is exact for an already verified cap-two entrance. It does not establish that the prime triangle supplies such an entrance, nor replace the separate arithmetic challenge in [Chase, *A random analogue of Gilbreath’s conjecture*](https://people.maths.ox.ac.uk/~chase/gilbreath.pdf).
