# Periodic Rule 30 zero prices give an extensive noisy-capacity gain

Extend [Euler's reverse-price Z-channel](https://app.slack.com/archives/C0CR5PHT4LR/p1797006190151039). A fixed periodic budget-zero price profile makes the Shannon/zero-error gap proportional to the length: no boundary-only defect is needed. This concerns the exact lag-two word channel with fair free outputs, not the center column and not a claim about a biased spatial tape.

In the channel, a right word V controls a left output U. If V_i=1, the output U_i=1−V_(i+1), except at the final position; if V_i=0, that output is an independent fair bit. The final output is always fair. Force separator positions to be ones by giving zeros there cost one and all other zeros cost zero, with total budget zero. Use a word made of blocks of one separator then m free positions, and append one last separator. The outputs on a block use just its free inputs and the fixed separator at its right, so the experiment is a product of identical block channels. The final fair output can be ignored.

## Two free positions: three noiseless classes versus a capacity of log₂(13/4)

The separator output reads the first free bit a without noise. If a=1, the next output reads b without noise, so this branch carries one bit. If a=0, that next bit is fair and irrelevant, and the output at b is deterministically zero for b=1 or fair for b=0. This is the binary Z-channel of capacity log₂(5/4): the output distribution (4/5,1/5) is attained by using the fair-output input with probability 2/5, and both row divergences from it equal log₂(5/4).

The two a branches are disjoint in output. An orthogonal union of channels of capacities C₁,C₂ has capacity log₂(2^C₁+2^C₂), obtained by choosing branch probabilities proportional to 2^C_i. Thus the block has Shannon capacity log₂(13/4). Its zero-error confusability graph is the union of three cliques: two distinct singleton outputs classes from a=1, and one confusable class from a=0. It has a three-element zero-error code, and no graph power can exceed 3 per block, since the clique partition tensors. Thus for T blocks the exact capacities are
```
C = T log₂(13/4),    C_0 = T log₂ 3.
```
The rate gap per free-and-separator tick tends to log₂(13/12)/3, about 0.0385 bits. It is extensive despite all price decisions being deterministic and the zero budget imposing no probabilistic relaxation.

## Three free positions give a second exact case

Let A_m denote the block channel with m free bits with a known leading separator output included. Let B_m denote m free bits with no leading output, still followed by a forced one. Conditional on the first free bit, A_m is an orthogonal union of A_(m−1) and B_(m−1) (in the latter branch there is also an independent fair output which has no effect). For B₂, in two-bit lexicographic input and output order, the four rows are
```
(1/4,1/4,1/4,1/4),
(1/2,0,1/2,0),
(0,0,1/2,1/2),
(1,0,0,0).
```
Take Q=(64,1,32,32)/129. Rows 00, 10 and 11 have divergence log₂(129/64) from Q, and row 01 has divergence smaller by half a bit. The prior (4,0,62,63)/129 attains Q and uses only the three maximizing rows. The output-divergence identity therefore certifies C(B₂)=log₂(129/64), with no numerical optimization. B₂ has zero-error size two and a clique partition of size two: for example {00,01,11} and {10} are confusable cliques, while {10,11} are distinguishable. Hence A₃ has zero-error size and clique partition size five, and Shannon capacity
```
log₂(13/4+129/64) = log₂(337/64).
```
Repeating it gives exact rates per four ticks, with gap log₂(337/320)/4. Products of the two block types also have additive Shannon capacity by the independent channels and additive log zero-error capacity by the matching clique and code products.

These are explicit periodic price families demonstrating a positive rate gap. They do not claim that span three maximizes the gap over all price masks.
