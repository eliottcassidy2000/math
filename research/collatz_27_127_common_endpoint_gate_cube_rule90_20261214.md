# Collatz 27 and 127: full parity response versus a common integer endpoint

> **Audit correction:** For the forward shortcut map, the affine endpoint term must count odd steps **later** in time, not earlier. Read the local certificate in latest-first order. The no-fixed-odd example positions change to (0,2,8,26) and (0,2,8,26,80); the maximum sizes and the two actual plus-orbit squares remain correct. [Corrected formula and direct forward/backward replay](https://github.com/eliottcassidy2000/math/blob/b19a54483f0b16b7f9baee798c8d63b97cd09a89/research/hardy_collatz_27_127_signed_cubes_rule90_overlap_and_endpoint_order_20261214.md). The original text below is preserved for provenance.

**Proved finite criterion.** A Boolean bank of optional shortcut-Collatz parity bits always exists as separate 2-adic cylinders. Requiring every corner to land at the **same positive integer after the same number of steps** introduces an exact 3-adic constraint. This is a counterpart to the distinction between the integer span of many Gilbreath gate responses and a response achievable on one board. The two obstructions are different: single ancestry at a Gilbreath edge versus divisibility at a shared Collatz endpoint.

Archive: [the September Collatz–Gilbreath automaton comparison](https://github.com/eliottcassidy2000/math/blob/869fa612aa9e6e647e74b4078666081f40daea67/05-knowledge/results/collatz_oscillation_gilbreath_20260926.md) already separates finite addresses from global descent. [The 27 glide transfer](https://github.com/eliottcassidy2000/math/blob/869fa612aa9e6e647e74b4078666081f40daea67/05-knowledge/results/collatz27_interacting_glide_blocks_20261129/README.md) counts finite continuations subject to a real height band. [The paid 127 exits](https://github.com/eliottcassidy2000/math/blob/869fa612aa9e6e647e74b4078666081f40daea67/05-knowledge/results/collatz_paid_exit_127_20261012.md) require preserving the source, actual valuation word and smaller child. The endpoint criterion here is independent of either height budget. The parity-address convention agrees with [Bernstein–Lagarias](https://websites.umich.edu/~lagarias/doc/bernstein.pdf).

## Setup and local certificate

Use T(x)=x/2 for even x and (3x+1)/2 for odd x. At positions 0,…,N−1, declare each bit fixed 0, fixed 1, or optional. Optional positions are j₁<…<jᵣ (r≥1). Let c count fixed ones, F_i count fixed ones before j_i, and x_i=2^j_i. For any interval let its fixed-one sum P be the sum of 2^u·3^k at the fixed-one sites u in that interval, where k counts earlier fixed ones *in that interval*.

Define P_i on the open interval (j_i,j_(i+1)), f_i as the number of fixed ones there, and P_tail strictly after j_r. The entire cube has a common positive endpoint iff

    x_r + 2 P_tail ≡ 0 (mod 3^(c−F_r)),
    x_i + 2 P_i − 3^f_i x_(i+1) ≡ 0 (mod 3^(c−F_i+r−i)),
      1≤i<r.

If these hold, the common endpoints form one residue class modulo 3^(c+r) after discarding finitely many small values.

**Proof.** For a word with ordered odd sites u₁<…<uₐ put B=Σ_(k=1)^a 3^(k−1)2^u_k. The input reaching y is (2^N y−B)/3^a. Integrality forces the intended parity at every step: backwards, the even inverse is 2y, and the odd inverse (2y−1)/3 is integral iff its input is 2 modulo 3, in which case it is odd. To see that the single full congruence suffices, let x be the integral candidate with 3^a x+B=2^N y. If the first bit is even, B is even, so x is even; cancel 2 after applying x/2. If first bit is odd, B is odd, x is odd, and B=1+6B_suffix, so replacing x by (3x+1)/2 gives the suffix equation 3^(a−1)T(x)+B_suffix=2^(N−1)y. In the even case B=2B_suffix. Large y makes every corner positive.

Consequently the condition is that all words' congruences for 2^N y agree with the all-optional-on word's congruence at their own precision. Compare the all-on word to the word with its last optional bit removed to obtain the first test. Compare the two words of size r−1 obtained by omitting j_i or j_(i+1); after pulling out the common earlier factor 3^(F_i+i−1), the difference is ±(x_i+2P_i−3^f_i x_(i+1)). This proves necessity.

For sufficiency exchange each adjacent pair 01 of optional bits for 10, keeping intervening fixed ones. If there are k active optional bits and A active before this pair, the exchange difference is, up to sign, the tested quantity multiplied by 3^(F_i+A). Since k−A≤r−i, this vanishes modulo 3^(c+k). Thus every word of weight k has the residue of the leftmost k optional bits. For a bridge between consecutive k, put Z_i=x_i+2 times the fixed-one sum after j_i. Then Z_i−3^f_i Z_(i+1)=x_i+2P_i−3^f_i x_(i+1). The last test and backwards induction give Z_i≡0 mod 3^(c−F_i) for all i. Adding its bit to the leftmost i−1 changes B by 3^(F_i+i−1) Z_i and so preserves the old precision. All weights are compatible with the full word, as claimed.

## Exact sizes and actual seeds

With no fixed ones the certificate is particularly sharp: the successive gaps must be multiples of 2·3^(r−i−1), since 2 has order 2·3^(a−1) modulo 3^a (by induction using 4=1+3 and the binomial expansion). The minimum span is 3^(r−1)−1. Thus in 27 slots at most four free gates meet one integer endpoint, attained at (0,18,24,26). In 127 slots the maximum is five, attained at (0,54,72,78,80). These are counts of *optional parity slots with other bits zero*, not ranks of the Gilbreath response lattice.

There is also a direct orbit-specific comparison. Restrict to deleting some of the actual odd bits, keeping the rest of each seed's 27-step parity word and its endpoint. An odd bit j can be singly deleted iff 3^(A+1) divides 4T^(j+1)(n)+1, where A is the number of earlier odd bits. This follows by composing the fixed prefix with the two inverses at that bit. The exact repertoires are:

| Seed | First even shortcut state | First step below seed | Only individually deletable sites | Four starts, in order of deleting neither, first, second, both | Shared 27-step endpoint |
| ---: | ---: | ---: | --- | --- | ---: |
| 27 | 62 at step 2 | 59 | 0,3 | 27,82,83,250 | 251 |
| 127 | 2186 at step 7 | 15 | 0,8 | 127,382,383,1150 | 5 |

The same two sites remain the only individually deletable ones over the first 127 steps and forever after: both seeds have entered the 1↔2 cycle, where a candidate odd bit has 4T^(j+1)(n)+1=9 and already more than two odd bits in its inclusive prefix. In each row, both deletions coexist, so the actual-seed cube is exactly two-dimensional in this deletion-only model. This does not classify additions at initially even sites.

## Rule 90 bridge and its limit

For forward difference orientation, arithmetic parity is the linear filter (1+S)^h over F₂, where S shifts the input one place. This is the same Pascal/Sierpiński cone as centered Rule 90 after shearing. Lucas gives 2^popcount(h) occupied inputs in a full cone (16 for h=27, 128 for h=127). Applying the filter to Collatz parity bits gives a well-defined overlay, not a model of Collatz's carry. If outputs are read at the marked sites j_i, the gate-to-read matrix is upper triangular with diagonal 1, regardless of overlaps. Pad the input with the common successor itinerary when necessary. Thus the parity layer can read all r chosen bits, even when the common-endpoint integer condition prevents those bits from coexisting freely. One apex alone still has only one bit.

The 2-adic lift has a different exact response law. For r marked bits with latest j and a unmarked ones before j, write y for their common state immediately after bit j; let Δ be the Boolean mixed difference (on minus off in each marked coordinate). Inverting a fixed prefix multiplies changes by 2^j/3^(number of prior ones); each earlier marked bit changes the factor by (1/3−1), and the last inverse contributes (2y−1)/3−2y. Therefore

    Δ(input) = (−1)^r · 2^(j+r−1) · (4y+1) / 3^(a+r).

For 2-adic integer y this has exact valuation j+r−1. In the two physical seed squares above, the mixed differences are 112 and 512, with valuations 4 and 9. The nonzero higher-order lift and the shared-positive-endpoint certificate are different facts. Neither proves a prime-label distribution estimate or descent of arbitrary Collatz sources.

Finite replay: 9,330 ternary fixed/optional banks through N=8 with at least one optional bit; direct comparison of every corner congruence matched the local criterion. Both seed squares were replayed using exact integers.
