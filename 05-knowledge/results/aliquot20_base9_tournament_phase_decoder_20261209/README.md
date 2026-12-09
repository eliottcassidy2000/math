# The 20-aliquot clock: recover 64 phases through edge or node reports

The [order-five carrier](../session130_blue_black_theorems_20261031/README.md) has 64 fixed-path tilings, 32 complement lines, 20 reflection-merged edge reports, and 10 merged tournament nodes. These numbers count different objects. The new question is how to recover the original phase using only repeated observations in a specified arithmetic clock.

## 1. Use the actual aliquot output as the clock

As in the [19–20–21 atlas](../nineteen_twenty_twentyone_aliquot_tournament_20261208/README.md), s(20)=22 and sigma(20)=42. For each prime p≡1 mod 8, multiplicativity gives
\[
s(20p)=22p+42=64+176r,\quad r=(p-1)/8;
\qquad W=s(20p)/16=4+11r.
\]
This is an exact integer, with an odd multiplier, not an identification of aliquot iterations with the tournament dynamics. Modulo 2^d the odd residue p modulo 2^(d+3) is recovered from W: solve r=(W-4)/11 modulo 2^d and take p=1+8r. Every W has infinitely many prime witnesses by [Dirichlet's progression theorem](https://arxiv.org/abs/0808.1408), unconditionally.

Gluing the earlier [base-9 coordinates](../chanpak_bott_cayley_periods_20261115/DYADIC_GRADES.md) to this actual output gives a new affine return rule. Multiplication of the source residue p by 9 gives precisely
\[
r\mapsto1+9r,\qquad W\mapsto9W-21.
\]
The 21 is the intercept (11−8·4), not a new explanation of the Chan–Pak hole. The affine center 21/8 is not integral in the 2-adics. In fact for every integer W and k>=1,
\[
v_2(F^k(W)-W)=v_2(9^k-1)+v_2(8W-21)-3=v_2(k).
\]
The valuation of 9^k−1 is 3+v_2(k), by factoring odd powers and then successive squaring. Thus every depth modulo 2^d gives a single cycle of exact length 2^d, into which the lower depths fit. At d=6 this is the actual 64-phase clock of aliquot residues. No claim that 9p is prime: the return specifies a residue, and the new prime is chosen in that residue. There is no bound on the least choice here. More generally any multiplier b≡1 mod8, b>1, gives F_b(W)=bW−(b−1)21/8; its period is 2^max(0,d+3−v_2(b−1)). Exactly the bases b≡9 mod16 have full depth, an exact first-failure threshold rather than a finite census.

For any coprime prime layer p on an anchor m, the same split is \(s(mp)=2s(m)+m+8s(m)r\). One first removes the divisibility of the difference by 8s(m) (or just its dyadic part) and keeps the anchor-dependent offset. At m=20 the raw result includes the particularly concise unshifted division by 16. Compare the older \(s(19m)=20s(m)+m\) identity: that readout keeps the source via a linear *difference of samples*; this one keeps it by proper normalization of one sample.

## 2. All-order geometric decoder from just two edge observations

Fix the natural Hamilton path on n vertices. In lexicographic order list the nonpath arcs (i,j), i+2<=j; the first gets binary weight 1. Let d=binom(n−1,2) and N=2^d. A report Q(x) is the orbit under C, flipping every free bit, and R, reflection of each arc (i,j) to (n−1−j,n−1−i). The unordered reports are individual quotient edges, not merely endpoint pairs or colors. There are f=floor((n−1)/2) fixed arc positions of R; C and CR act without a fixed tiling for n>=3. Burnside gives (2^d+2^((d+f)/2))/4 reports. At n=5 the fibres have sizes two (8 reports) and four (12 reports). A uniform tiling retains 4.25 bits in the report and loses 1.75 bits conditionally; log2(20) is not the actual entropy of this nonuniform output ([Shannon](https://www.mpi.nl/publications/item2383162/mathematical-theory-of-communication)).

**Boundary decoder theorem.** For every n>=5, Q(x) together with Q(x+N/4 mod N) determines x. Negative quarter-turn works too, by translation. This is a statement about two exact quotient-edge observations in a fixed bit chart, not two observations of their endpoints.

Proof: R pairs the two highest bits with the two lowest in reverse order. On these four boundary bits R is ordinary reversal, C is complement, and the probe T adds 4 mod16. It does not move any middle bit. Suppose y=g(x) and Ty=k(Tx) for g,k in {I,C,R,CR}. On four bits the only possible pairs (g,k) are
\[
(I,I),(I,R),(I,CR),(R,I),(R,CR),(CR,I),(CR,R).
\]
This finite list is obtained by substituting the sixteen four-bit words (exact replay included). If g=I, y=x. If k=I, invert T to get the same. In the remaining two cases the middle word would have to equal its own complement, impossible because d>=6 leaves nonempty middle. Thus the same outer four-bit check proves recovery at every n>=5 without any search on middle bits. On the aliquot chart, the advance F^(N/4)(W) differs from W by an odd multiple of N/4. In fact the multiple is constant mod4: after factoring 9^(N/4)-1 its odd part of the increment is times 8W−21, constant modulo four. So the same proof applies in the W bits without computing any discrete logarithm. One observation cannot suffice because each tiling shares at least its C partner.

Likewise any congruence/factor of the deterministic cyclic shift is invariant under translations. If the quotient-edge report admitted a nontrivial period modulo N, it would have the half-turn period N/2, since the period subgroup is a nontrivial subgroup of a cyclic 2-group. But Q(0) has only 0 and N−1. For n>=4 it does not contain N/2. Thus no coarser deterministic shift of Q can keep all reports. Two-time observability is stronger than pretending the single-time quotient is a clock.

## 3. Exact order-five boundary between edge and node compaction

In the native exponent chart x=j, the successful second offsets for edge reports are 16,20,24,28,36,40,44,48. In the raw aliquot W=F^j(4) chart, there are 16 successful offsets: 6,14,15,16,17,24,26,27,37,38,40,47,48,49,50,58. The quarter-turn survives both charts, the additional offsets do not.

For the 10 node reports (unlabeled tournament modulo converse), any pair of prescribed reads distinguishes at most 44 of the 64 clock positions in either chart. The maxima occur at offsets ±3 for the exponent clock and ±12 for W. One edge read and one node read also fail: the maxima are 61 and 60 respectively across those clocks. Three node reads suffice: (0,1,4) for exponent bits and (0,1,5) on the aliquot clock. There are 15 and 30 successful triples respectively after fixing one read at 0. The replay computes labels independently by minimizing over all 5! relabelings and both converses, then checks every allowed offset pair and triple. It also checks that the all-order quarter-turn holds at n=6. This gives a genuine distinction between losing *which line* an endpoint belongs to and losing only its phase on the line. The number 44 here is a maximum of joint reports, not an identification with the prior Chair 44 geometry.

## 4. What transfers to adjacent work

* **Rule 30.** The [six-bit response work](../rule30_six_bit_context_optimal_probe_compression_20261209/README.md) also uses a 64-context carrier, but its local derivatives define a different observation alphabet. The transferable object is the unresolved-pair list: a prospective probe is a set of pairs it separates, and a valid bank must hit every unresolved pair. It is not a bijection of Rule 30 outputs and the 20 tournament edges.
* **Collatz, decimal carries, and hardware of the proof.** Changing arithmetic chart doubles the number of successful edge offsets, while the guaranteed quarter-turn depends only on the outer four bits and a nonempty middle. This is the same kind of distinction as marking the carry in the [998001 decimal study](../decimal_998001_digit_power_period_carry_20261209/README.md): retain the address on which the next action is applied. Here the output shift is a dyadic isometry (no digit erased); a three-odd-step Collatz branch can erase ternary input. No convergence follows.
* **GRH continuation.** The [marked elliptic prime-pair reader](../grh_prime_pair_geometry_torsion_20261209/README.md) proves that any fixed progression can contain both kinds of cubic Frobenius in its split quadratic rail. Therefore even perfect reconstruction of this 64-clock cannot recover the elliptic line action. The constructive lesson is more pointed: the quarter-turn works because it *mixes* the sides that reflection pairs. A future arithmetic probe needs to transport the same elliptic line across comparisons, not simply read more digits from the same dyadic orbit. A search for effective short-prime representatives on this rail would be different from a proof of that nonabelian bound.


## Continuation: whole populations, not just single phases

[Phase tomography](../aliquot20_phase_tomography_20261209/README.md) treats unpaired histogram readings rather than an observed individual trajectory. At order five, two quarter-turn joint histograms recover all 64 phase masses by a forest decoder. Edge histograms alone always lose exactly the alternating mode; the order-20 clock modulo 41 supplies that parity. The quarter-turn fails for mixture recovery at orders six and seven, even though other lags work. The exact criterion is absence of alternating circuits.
