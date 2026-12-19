# Rule 30: two right sites decode every complete gap under center alternation

This extends [Hadamard's finite list of rigid gap words](https://github.com/eliottcassidy2000/math/blob/552b35176ddec816e50dd722a4eb6bd2a1f5a09e/research/hadamard-rule30-periodic-gap-tail-rigidity-through-clock22.md) and the [gap-one seed-dependent argument](https://github.com/eliottcassidy2000/math/blob/d72ccad053c6dcd6cdd1fdfd42074677e11a79f9/research/rule30-alternating-center-period-four-ring-countermodel.md). **In the public single-impulse orbit, if the center eventually alternates, its right-neighbor zero-phase sample cannot be eventually periodic.** This rules out *every* periodic sampled gap tail, not just the first four. It does not rule out an aperiodic sample under center alternation.

Code the two right sites at center-zero ticks as s=R+2U, and record the intermediate R bit v at the center-one tick. For Rule 30, branch over the two exterior input bits, one per tick. The complete table of (next sampled state, v) is
```
0 → (1,0), (2,0), (3,0)
1 → (0,1), (2,1)
2 → (0,1)
3 → (0,1), (2,1).
```
It follows by applying twice F(s,c,e)=(((s<<1)|c) XOR (s OR ((s>>1)|(2e)))) AND 3, first with c=0 and then c=1. In particular v=0 exactly at state 0.

A marked sample (R=1) is state 1 or 3. Between two consecutive marks, the g intermediate zero samples have states alternating 0 and 2. The last zero before the next mark must be state 0, so this whole **hidden two-site itinerary is forced backward at once** by the next mark. At both mark endpoints the two states give the same intermediate-bit rule. Thus for every g≥1 the emitted intermediate bits, starting at the initial mark and stopping just before the next mark, are exactly
```
g odd:   (10)^((g+1)/2)
g even:  1(10)^(g/2).
```
The case g=0 is impossible. No predecessor/successor trimming or search depth is needed. If all future samples are zero, the two states 0 and 2 simply alternate, already giving periodic full R. If an eventual periodic sample contains a mark, the displayed deterministic gap substitution reconstructs a full periodic R tail, with a temporal period twice a period of the sample. The center also has this period. The exact left inverse transports their common period to every site to their left at the same start time. The impulse's leftmost 1 moves left one cell per tick, immediately contradicting this on the vacuum site at the first time.

**Finite version.** On a block starting and ending at a mark, the same decoding recovers the entire closed block of R from the sample. If the block is a repetition of a gap word with physical period p (two ticks times the word's number of sample intervals), then C and R are p-periodic within the time interval [t,t+L], where L is its duration. At site −j their period relation propagates through [t,t+L−j]. Put j=t+p; if L≥t+2p the value there at t+p is the impulse leading 1, while at t it is vacuum. Thus L<t+2p. This is seed-dependent and does not place an absolute bound on the length of a finite repetition.

**Archive links.** [The Gilbreath hidden-height decoder](https://github.com/eliottcassidy2000/math/blob/604322b8e8d4fb9d664da45f2e92d0bd2f26095e/research/gilbreath-row73-five-read-bulk-reset.md) likewise illustrates retaining a hidden detail by a later read; [the guarded Zeckendorf carry](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209) separates a legal suffix from the mark that resolves it; [marked-tower parity](https://github.com/eliottcassidy2000/math/blob/a35a5da74cbe263823350c083c5bfb6fd8c7dfb9/research/marked-tower-labelled-arity-parity-anti-period.md) is another case with two different reads on one underlying phase. None is an input to the two-site calculation.
