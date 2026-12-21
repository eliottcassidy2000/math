# Tournament-count bits read bounded Gilbreath curvature exactly

This combines [Erdős's four-bit prime-double decoder](erdos-a000568-four-bit-prime-doubles-coxeter-overlap.md), the [odd-loop phase gluing](gauss-a000568-cyclotomic-dynkin-gluing.md), and the [marked Gilbreath staircase](gauss_gilbreath_disjoint_staircase_obstruction_and_marked_colours_20261213.md). The resulting decoder reads integer magnitudes, not just the Rule 90 projection.

Let p_i be consecutive odd primes at least 7; put g_i=(p_(i+1)-p_i)/2. The four bits of A000568(2p_i)/2^p_i modulo 16 recover p_i modulo 32 by Erdős's formula (even outputs for p=4j+1, odd for p=4j+3, and both linear maps invert modulo 8 after the parity split). Consequently three adjacent tournament values give
`d_i = g_(i+1)-g_i = (p_(i+2)-2p_(i+1)+p_i)/2 mod 16`.
This reads curvature. There is no bound on either g_i separately.

**Sharp cutoffs.** With the promise |d_i|≤8, the centered circular distance of d_i mod 16 reads |d_i|. Add one wheel bit w_i that reports whether the three primes all have the same residue modulo 3. Then |d_i|≤10 suffices. Indeed 2d_i ≡ p_i+p_(i+1)+p_(i+2) modulo 3. Each summand is ±1, so w_i is exactly the test 3 divides d_i. Once a residue is folded, the possible magnitudes below 16 are a and 16−a, where 1≤a≤7; the special folded residues 0 and 8 have one magnitude. The new pairs at caps 9 and 10 are (7,9) and (6,10), separated by w_i. Even with cap 15, the wheel misses only folded classes 2 and 5, i.e. the pairs (2,14) and (5,11). The other ambiguous classes need no sign read.

For an entire half-gap window obeying the bound, the absolute first-difference row Dg is decoded and all deeper integer rows follow by iterating D(x)_i=|x_(i+1)-x_i|, with no new signs needed. To reconstruct a leading Gilbreath wall, the starting boundary entries must also be carried. In particular a local window does not certify the prime-2 wall.

Generalization: for modulus M=2^k with k≥3, residues alone give cap M/2. The same wheel bit gives cap M/2+2 since exactly one of M/2−j and M/2+j is divisible by 3 for j=1,2. Additional local magnitude reads are needed only when a≡−M (mod 3) and both candidates fit. With the full mod-3 phase rather than one bit, CRT reads d_i mod 3M, giving cap 3M/2. These are local readout guarantees, not assertions of phase coverage or global uniqueness given extra data.

## Sharpness on actual consecutive primes

Sieved for consecutive primes, then compared their ordered residue triples.

- Mod-32 collision at cap 9: (6577,6581,6599) and (22193,22229,22247) both read (17,21,7), with half-gaps (2,9) and (18,9). Their magnitudes are 7 and 9. The wheel bit repairs this collision.
- Mod-32 plus wheel-bit collision at cap 11: (659,661,673) and (8467,8501,8513) both read (19,21,1), with wheel bit zero. Their half-gaps are (1,6) and (17,6), so their magnitudes are 5 and 11. Full mod-3 phase distinguishes them.

Thus 8 and 10 are sharp even for local queries on genuine consecutive primes, not just freely constructed words. For the Gilbreath staircase, the operative color is the curvature residue plus only the necessary wheel/branch mark, rather than the absolute gap height or a color that remembers just XOR. No infinite prime curvature bound or conjecture proof follows.

## Does the lost bit reach the apex?

Sometimes. The consecutive five-prime blocks (13297,13309,13313,13327,13331) and (107761,107773,107777,107791,107827) match all five tournament reads and all three wheel bits. Their curvature magnitudes (4,5,5) and (4,5,11) give local half-gap apexes 1 and 5 respectively. But the consecutive seven-prime blocks starting at 444167 and 631847 give curvature rows (0,2,2,8,11) and (0,2,2,8,5) with matching reads. Both second difference rows are (2,0,6,3), so the bit is erased before reaching the apex. For a single ambiguous terminal curvature of size a or M−a, the next row forgets it exactly when the neighbor is M/2 (apart from the trivial a=M/2 case). This is the exact marked sibling rule for a terminal wrap.
