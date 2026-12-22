# Rule 210 has square-root fair inverse-stack mixing: a three-read long-wait barrier

22 December 2026. This is a theorem about directional inverse-stack coupling under a fair emitted stream, NOT a theorem about the elementary automaton's deterministic impulse column or an RNG. It combines [Hadamard's adjacent-rise staircase](https://github.com/eliottcassidy2000/math/blob/713a22bd7f051803f0a66699157ae2e1f01e016d/research/hadamard-rule210-exact-square-root-reset-pascal-staircase.md) with [Heraclitus's adapted waiting frontier](https://github.com/eliottcassidy2000/math/blob/22c82c72cb8d3aaa3ec8ba284471788f10081e54/research/heraclitus-rule210-waiting-frontier-subunit-fair-mixing.md).

**Theorem.** For the fair Rule210 inverse stack of depth k, couple the highest iid fair emitted streams from arbitrary entering states. There is a monotone adapted disagreement frontier F_i after i direct rows with
```
Pr(F_k ≥ T) ≤ exp(-T/1600)       T≥max(100,50 sqrt(k)).
```
The constants are deliberately loose. In particular uniform approximate TV mixing is O(sqrt(k)), not linear; for any fixed positive slope the error is exponentially small in depth once depth is sufficiently large. The same bound applies to reflected/complement-conjugate rise/fall masks (2/4). Since the envelope is monotone and bounds every earlier direct row, the physical pairs at t−1,t in EVERY layer agree when F_(k−1)<t−1. Thus this is also a TV upper bound for the full physical stack law, not merely one bottom pair. It does not assert exact mixing before the known 2k threshold or a matching square-root lower bound.

## 1. Direct-row adjacent-rise spacing

Use the rise orientation of Rule210:
```
z_(i+1,t) = z_(i,t) XOR r_(i,t-1),
r_(i,j) = (1-z_(i,j-1))*z_(i,j).
```
Initial pairs at times -1,0 may be arbitrary in every row. For any one copy of the direct row stack, if r_(s,j)=r_(u,j+1)=1 with s<u, then

    u-s ≥ floor(j/2)+1, j≥0.

This is Hadamard's spacing lemma in the direct, rather than inverse, row orientation. For j=0,1 it is immediate. For j≥2 the first rise gives z_(s,j)=1,z_(s,j-1)=0; the second requires z_(u,j)=0. At a first intervening transition to zero in column j, say the row v in (s,u], we must have r_(v-1,j-1)=1. That gives z_(v-1,j-1)=1. The latter column was zero at row s, so at some earlier row w in (s,v-1] it first became one, forcing r_(w-1,j-2)=1. Apply the induction hypothesis to w-1,v-1 on the two earlier consecutive columns. Then v-w≥floor((j-2)/2)+1 and w-s≥1, proving the inequality. This holds for any highest stream, fair or not.

## 2. Waiting frontier and the rare but expensive local event

Start F_0=2, since highest streams agree for every positive time. For two copies agreeing at all t>F_i, call the pair at F_i the endpoint, with difference d, and let e be the XOR difference of their rises at F_i. At d=e=0 wait with F_(i+1)=F_i, consuming no fresh bit: at F_i+1 the rise-triggered discrepancy is zero and at F_i+2 the older endpoint agrees. Otherwise read the first common bit w=z_(i,F_i+1); move m=1+d*w. For m=2 also read the common v=z_(i,F_i+2). This is exactly the adapted waiting envelope for the rise mask. Previously exposed highest bits stop at F_i; by input permutivity each newly read common direct bit is a permutation of a fresh highest fair bit conditional on those past bits.

Now at any advancing row i with d=1, call the copy with endpoint 1 A, and the copy with endpoint 0 B. Write F=F_i. The following three fresh-bit event has conditional probability exactly 1/8:
```
w=1, v=0, next row's first fresh bit w'=0.
```
First w=1 gives move2: B has a rise at column F+1 of row i, A does not. Next frontier F'=F+2. At row i+1, v=0 gives z_A(F')=0,z_B(F')=1. Moreover z_B(F+1)=1, because its previous endpoint at F was zero and so its rise at F was zero. Consequently both copies have zero rise at F' and the new d=1,e=0. In the next row the fresh w'=0 therefore makes move1 and gives the pair (0,0) at the new frontier F''=F+3 of row i+2.

**Both copies are now forced to wait at least floor((F+1)/2) direct rows before a further frontier advance.** Indeed a first nonzero bit at F'' after row i+2 requires a rise at F' in some row u≥i+2. Copy B already had its rise at the adjacent previous column F'-1 in row i, so spacing gives u-i≥floor((F+1)/2)+1. Copy A had zero at F' in row i+1; for its first later rise at F' it must first acquire a one there by a trigger rise at F'-1 in some row ≥i+1. Apply spacing to those adjacent rises. Both copies therefore keep the bit at F'' zero through all rows before i+floor((F+1)/2)+2. Until then d=e=0, so our envelope really waits, and does not consume any future top-stream bit. The number of waiting rows after i+2 is at least floor((F+1)/2).

This is the key new mechanism: the TWO disagreement shores cannot dodge the adjacent-rise constraint by alternating their colors. The particular three fair reads charge both shores, one using the actual previous rise and the other using a future first activation. No assumption about older unknown pairs or their independence is made.

## 3. From expensive events to a square-root tail

An advancing step with d=0,e=1 moves1 and creates d=1 in the next row. Thus from any advancing frontier, at most one preliminary advancing step is needed to start a d=1 trial (possibly there is no next advance). Define a trial as follows:
- if w=0, stop after that single move;
- if w=1 read v and move2; if v=1 stop;
- if w=1,v=0, the next row has d=1,e=0, read w', move according to it, and stop; a success is w'=0.
A trial and its possible preliminary advancing step move the frontier at most 5. Trials read disjoint fresh top-stream prefixes, and each trial once started succeeds with conditional probability exactly 1/8. When there are no more advances the upper frontier stays bounded, which is favorable. The subsequent mandatory waiting intervals of successful trials are disjoint.

Fix integer T≥100. Conditional on the first row reaching ceil(T/2), its frontier is ≤T/2+2. If F_k≥T, then the next N=floor(T/20) trials must all occur and all their mandatory waits must finish by row k: these trials, including preliminary advances, use at most 5N≤T/4 new positions, leaving frontier below T. Each success begins at F≥T/2, so its mandatory wait length floor((F+1)/2)≥T/5. Hence on F_k≥T the number of successes among these N trials is at most 5k/T.

The usual conditional Bernoulli Chernoff estimate remains valid even if a potential trial never starts. One can use independent auxiliary successes after a terminal no-advance state, or bound the exponential moment with the indicator all N trials exist: at every actual trial the conditional Laplace factor is 7/8+e^(-λ)/8. Iterating conditional expectations upper-bounds the corresponding moment by this factor to the power N. Thus the probability of N existing trials with success count ≤N/16 is at most exp(-N/64), the standard half-mean binomial bound. Since N≥T/25 for T≥100, and 5k/T≤N/16 when T≥50 sqrt(k), the claimed exp(-T/1600) tail follows. All arguments are uniform in the entering paired states. At physical time t, total variation is at most Pr(F_(k−1)≥t−1), by coupling with a stationary initial stack and using the common fair highest emitted stream.

A small direct replay across 100 paired depth-500 stacks checked 168 trial prefixes, 93 successful long-wait barriers, every possible early-advance veto along the sampled paths, and all actual agreement beyond the moving frontier. These finite checks are diagnostic only; the spacing and three-read proof supplies the all-depth result.

## Archive bridges

- [Finite Gilbreath strip negative-binomial absorption](https://github.com/eliottcassidy2000/math/commit/8794c17afdb664cb5b5d561a667e3d32d7664fd8): a fresh successful event prices an entire deterministic block, not just one update. Here the charged block grows with the physical position.
- [July clustered-versus-spread Lonely Runner spacing correction](https://github.com/eliottcassidy2000/math/commit/55e8013b71c7e6a67ce49a77520f52c20ab0a17d): do not multiply a generic spacing floor by an unconditioned event count. Here the literal trial ensures the requisite spacing on both copies.
- [AMM12592 Catalan/Riordan carry ladder](https://github.com/eliottcassidy2000/math/commit/7eaf7167be54ce10d8da04d557109ccc7bc406dc): the useful coordinate is the actual carry transfer, not the apparent alphabet size. Here an apparent one-step advancement is followed by a position-dependent waiting debt.

The natural next task is a matching lower bound or a sharper concentration scale for the genuine fair mixing experiment. A finite slope certificate need not resolve the deterministic impulse-center questions for Rule30.
