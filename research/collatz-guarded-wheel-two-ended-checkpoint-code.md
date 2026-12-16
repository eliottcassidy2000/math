# Exact growing-wheel checkpoints on guarded Collatz gap packets

**PROVED for the guarded packet family, on either signed rail.** A larger wheel can pool several blocks in one observation, but its dyadic precision reads forwards and its ternary precision reads backwards. The two windows, including their exact edge cutoffs, are given below. This does not bound unrestricted queries of exact heights or determine whether an infinite escaping orbit exists.

Use the [guarded family with common fixed-wheel transitions](collatz-fixed-wheel-interior-queries-linear-gap-loss-lower-bound.md). Let A=(1,3) and B=(2,2) be odd-to-odd valuations. Packet i is d_i common unit hops, followed by A^R or B^R (the bit), followed by s common unit hops. Its shortcut duration is L_i=d_i+4R+s, and its odd count is o_i=d_i+2R+s, independently of the bit. For a fixed odd Q prime to 3 choose R divisible by Q phi(Q), as in the guarded construction. This guarantees both packet maps coincide modulo Q. We may use the same surplus-balancing schedule and common preparation; none of the precision claims requires that schedule.

Fix finite precision budgets in advance and choose each genuine integer seed in its prescribed parity cylinder and one common class modulo Q times a sufficiently large power of 3. Append enough common unit hops after the last observation for every requested dyadic lookahead. CRT gives all 2^N possible choices of N bits, with the same initial odd-part residue. This is a family of different finite integer trajectories.

## What a mixed-power read sees

Let boundary j be immediately after packet j (boundary 0 precedes packet 1). Read the table size 4x+sigma there modulo 2^(b+2)·3^e·Q. This contains the height mod 2^b and mod 3^e, together with the prime-to-six part. It depends on, and injectively identifies, exactly the bits in these two windows:

    past:   i<=j with s + sum_{i<r<=j} o_r < e;
    future: i>j  with d_i + 1 + sum_{j<r<i} L_r < b.

Both endpoints are strict. Their union is a contiguous block interval abutting the queried boundary (with a possibly empty side).

**Ternary read.** Acting on height, A and B have the same slope 9/16 and a difference of signed intercepts of absolute value 1/8. After R repetitions the difference still has v_3=0, since the geometric sum is 1 mod 3. The common tail of s odd hops raises that to s. Each later packet transfers an earlier difference by a unit times 3^o_r. For two distinct bit histories the latest differing packet i<=j therefore contributes at exactly valuation s+sum_{i<r<=j}o_r, strictly less than any earlier contribution. There is no cancellation. The effect of the different actual initial seeds vanishes at every precision under consideration by the common CRT head. Scaling by 4 to pass to table sizes leaves this valuation unchanged.

**Dyadic read.** A parity length b equals one residue of the current height modulo 2^b, and conversely. The first differing future packet i>j has equal timed parities for all common earlier packets, for its d_i head hops, and at the first odd source of its core. One shortcut later, A has already returned to an odd height whereas B is still even. The first differing bit index is therefore d_i+1+sum_{j<r<i}L_r, giving exactly the stated criterion. Past bits have no influence on this forward-address read. The factor 2^2 in the requested table precision is needed because table size is 4x+sigma.

**Other odd primes.** The read mod Q is common, because complete packet maps agree modulo Q. No independence assumption is made about residues: CRT and the two exact valuation comparisons explain the two windows.

## Exact erasure and fault tariff for a fixed plan

Take any fixed finite list of such observations, each with its own boundary and precision. Let c_i count the windows that cover packet i. Two data words differ at a query iff their bit vectors differ on its window. Thus the minimum Hamming distance of the observation code is exactly min_i c_i: a single-bit toggle attains that minimum, and any multi-bit change disagrees at all queries covering any one of its changed bits.

Consequently the fixed plan uniquely determines all bits with E arbitrary wrong answers and S erased replies iff every packet is covered at least 2E+S+1 times. This is also necessary and sufficient for exact detection of any break versus all intact, under the same worst-case fault model. Necessity uses the all-intact word and a single-bit toggle; sufficiency uses disjoint error-and-erasure balls. Both count the same number of actual broken gaps because a B packet contributes 2R and an A packet contributes zero. Without faults, even an adaptive exact count must cover every bit along the all-intact transcript.

The past window spends one precision unit for every intervening odd update, not one per packet; the future window spends one per intervening shortcut step. A decoder gets many packet bits from one growing wheel only by paying these ordered precision costs. No fixed universal wheel escapes the linear obstruction.

## The best location of one growing read

To cover packets a through c with a single read at boundary j (a−1<=j<=c), the least required height precisions are

    b_j = 0 if j=c; otherwise d_c+2 + sum_{r=j+1}^{c−1} L_r,
    e_j = 0 if j=a−1; otherwise s+1 + sum_{r=a+1}^{j} o_r.

Among interior boundaries a<=j<c, moving the read one packet to the right changes log(2^b 3^e) by o_(j+1) log 3 − L_(j+1) log 2, exactly the log bare multiplier of the packet being moved across the boundary. Thus the best interior location is a minimum of the packet-boundary log-surplus walk, with the two outside boundaries checked separately. The table encoding contributes at most the common extra dyadic factor 4, which can be omitted when there is no dyadic height read. On the near-balanced greedy schedule all interior choices have comparable cost with a constant independent of the number of observed packets.

Replay: choose R=1, Q=1, s=2, four head sizes (2,3,2,3), and fix the initial class mod 3^14; realize each of the sixteen parity words with sixteen outgoing guard hops. For both signs and every pair of realizations, five boundaries, b=0,…,14 and e=0,…,14, compare actual height residues with equality on the prescribed windows. All 270,000 checks agree.
