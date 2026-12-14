# Keep the borrowed columns: the terminal Pascal pulse lives on one edge of a cycle

[Euler's sheared certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/24eaf880352b161b90d1cd4ff60cbe0bd4aea32b/cards/marked-ray-escape/gilbreath-sheared-pascal-support-certificate.md) discards low columns whose high carry depends on the path's right-deletion offset. [Nemenyi's gate dictionary](https://github.com/eliottcassidy2000/math/blob/bf66f503d92ffe81414daa97bb0b1e61bbb86496/research/gilbreath_terminal_pascal_gate_dictionary_toll_20261214.md) and [Kaczynski's projected multiplicity test](https://github.com/eliottcassidy2000/math/blob/b0f10fc2b1fc74566962aef05f40f3175698941f/research/gilbreath_borrow_aligned_lucas_pulse_multiplicity_20261214.md) price the gates on the retained columns. Here we keep the formerly discarded columns as well: a single pulse can now light up two high-coefficient indices, but they must be **cyclic neighbors**. The gain is the ability to use phases when r is as large as P−1, not to strengthen every no-borrow panel.

## Exact high carry and coefficient support

Let P and M≥2 be powers of two, and 0≤r<P. By the [retarded pulse synthesis](https://github.com/eliottcassidy2000/math/blob/6c8ebf237ae8a564eba3c805cfd766a25e0e7af7/research/gilbreath_retarded_pascal_pulses_and_joint_prime_phase_tolls_20261214.md), a path with at most r right deletions and H odd siblings represents the first n−r prime sign bits as a sum of at most H+r+1 pulses. A pulse at index i is 1[j ⊆_2 (n−e−i)] with 1≤e≤r+1. Write n=PQ+s, i=Pt+y, d=e−1, a=(s−1−y) mod P. Let ℓ_min=floor((s−y−r−1)/P), shear t=w+ℓ_min+1, and put h=Q−w−1. The low argument is (a−d) mod P. The high argument is h+c with
    
    c=1[d≤a<r].
    
Indeed `floor((s−y−e)/P)=floor((s−y−1)/P)−1[a<d]`, and r is the maximum d. For fixed s there is one residue permutation y↔a. Relative to no time offset, use shift +1 on a<s and a≥r, shift −1 on a≥s and a<r, and shift 0 elsewhere. Taking w starting at 1 guarantees no negative time. Checking aligned starts w=1,…,M covers every residue needed for a full block of M; all accessed original times are between 0 and 2M. Thus the first N=P(2M+1) prime signs are enough for all configurations, when n≥N+r.

On one aligned high block read x=M−1,…,0 with h=MB+x. Split the binary mask j into low part j₀ (base P), middle part k (base M), and high part j_H. Use g(a)=1[j₀⊆₂(a−d mod P)] and b(a)=c·g(a). Put η=1[j_H⊆₂B] and η'=1[j_H⊆₂(B+1)]. After reversing the block and taking its lower Pascal transform, the coefficients have these three possible contributions:

- η g at slot k;
- η b at slot k−1, if k>0;
- (η XOR η') b at slot M−1, if k=0.

To see this, for c=1 replace the low high-coordinate test binom(x,k) by binom(x+1,k), equal to binom(x,k)+binom(x,k−1) mod 2. At x=M−1 only k=0 can test positively across the carry to B+1, so the extra correction is the last-position spike and remains at slot M−1 after the subset transform. For c=0 there is no change. The claimed cyclic adjacency includes exactly this wrap from slot 0 to slot M−1. The replay also checks this identity by direct inversion on 1,557,248 small pulse fixtures.

## Pricing a cycle without double charging a pulse

On any fixed selection of low phases in a-coordinates, make one dictionary from all g and b over 0≤d≤r and 0≤j₀<P, including zero. Classify each observed transformed slot vector: zero costs 0, a nonzero dictionary vector costs 1, a sum of two costs 2, anything else costs at least 3. The dictionary does not depend on s. Restricting phases can only lower this bound.

For any independent set of slots on the M-cycle, at most one of its slots is hit by any single physical pulse. So its total price lower-bounds the pulse count. Maximize over independent sets, then minimize over the P possible residues s and M aligned-window starts to get L. The result is H≥L−r−1. The maximum can be computed by a two-state path recurrence, once excluding slot 0 and once including slot 0 and forbidding the final slot. The graph charge is optimal if one forgets all joint gate-label information and remembers only slot demands and that one pulse can cover a singleton or a cyclic edge: the linear program for that abstract demand cover has integral primal and dual (the cycle is bipartite and its incidence matrix is totally unimodular), with the weighted independent set as dual optimum.

The sibling toll is integer, not an assumed random parity model. Every odd skipped sibling costs at least one unit on a nonnegative absolute-difference maximal-parent path. A first orange cell in the newest r+1 gaps under the last-black collar therefore requires full prime gap at least 2(L−r+1). The certificate is permanent at its specified fixed radius. It does not supply a scale-free result for growing r or close the actual 6→2 case.

## Replay on the actual prime tape

| P | M | Radius r | Prime signs N | Last sieve prime | Tested panels | Cycle price L | Odd toll at least | Full gap at least |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 256 | 31 | 16416 | 181031 | 8192 | 384 | 352 | 708 |
| 64 | 256 | 63 | 32832 | 386921 | 16384 | 384 | 320 | 644 |
| 128 | 256 | 127 | 65664 | 823243 | 32768 | 384 | 256 | 516 |
| 128 | 512 | 127 | 131200 | 1744423 | 65536 | 768 | 640 | 1284 |
    
For the widest case, we read 48 of the 128 aligned low phases and the first 131,200 actual prime labels; only one phase of that P-wide panel is borrow-independent at radius 127. The new bound is 640 odd siblings for all n≥131,327, hence a gap of at least 1,284 for a first failure whose previous black depth is at most 127. The parked phases are exactly what make the P=128 proof possible. This is not a claim of the best fixed-band certificate among all choices of larger P and longer prefixes.

For contrast, using *only* the borrow-independent columns with the original Nemenyi dictionary, but retaining them all rather than projecting to 24, gives the permanent lower bound 734 odd siblings for r=31 from N=32,832 prime labels (Nemenyi's projection gives 727 on the same prefix). At P=128, M=512, r=63, N=131,200 every kept slot is outside the two-gate dictionary in every alignment. This gives 1,472 odd siblings and necessary full gap 2,948 after cone length 131,263. The wide and narrow tests are different uses of the same prefix.

### Combine the two prices without double spending

Index a pulse by its middle mask k even if the high gate vanishes and only a wrapped spill remains. Let x_k be the number of pulses of that type. The unborrowed phases at slot k see only pulses of type k, so their dictionary price F_k gives x_k≥F_k. The all-phase price C_k gives x_k+x_(k+1)≥C_k, with indices cyclic. Thus one can charge `sum F_k + MWIS(max(0,C_k−F_k−F_(k+1)))`, where MWIS is the maximum weighted independent-set sum on the cycle. This dominates both individual coarse charges on the same aligned window; the cycle transform and the two dictionaries are needed before doing this subtraction. The displayed table uses the plain all-phase cycle charge, not this optional joint bound.

[Replay](fermat_gilbreath_borrow_cycle_gates_replay_20261214.mjs).
