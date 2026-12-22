# Exact two-shore comparison budget for any number of lies and any physical multiplicities

Two unknown binary shores (x,y) have a known zero anchor. Available comparison types are (x,y,y-x), with (a,b,c) *distinct physical copies*, respectively. A comparison may not reuse a copy; at most (t) answers may be arbitrary lies. The unlimited-copy one-lie problem occurs in [Euler's eight-shore contraction](https://github.com/eliottcassidy2000/math/blob/7d0a2585abe3fe68b4270c31fa0bce18716be67b/research/euler-gilbreath-one-lie-eight-shores-exact.md), with [Euclid's reread extension](https://github.com/eliottcassidy2000/math/blob/df3c19da5d57bcce042dbd6a6d51ee68310aa4ec/research/euclid-gilbreath-eight-shores-unlimited-copies-maximal-cycle-obstruction.md). The exact general answer is:

- Recovery is possible iff (a+b,a+c,b+c>=2t+1).
- Whenever it is possible, the optimal worst-case query depth is exactly (3t+2), **even with ordinary XOR answers**. Signed answers cannot improve this budget.
- An especially strong upper bound: any adaptive XOR policy which chooses an unread comparison separating at least two currently possible tapes reaches the answer within this budget. The required physical multiplicities have no further adaptive obstruction.

The claim concerns two unknown bits and independent per-comparison lies, not a shared corrupted physical vertex.

## Lower bounds

The full fixed comparison bank has minimum Hamming distance (min(a+b,a+c,b+c)) for either signed or XOR readings: take pairs of tapes differing in just x or just y, or 00 and 11. The other pairs do not decrease this distance. Distance less than (2t+1) permits a single received word within (t) of two tapes. No adaptive algorithm can distinguish those tapes even by observing that entire word.

For the depth lower bound, restrict to the chain (00,01,11). Every signed comparison has at most two distinct truthful answers on this triple. Give each candidate (t+1) remaining lives, losing one each time its true answer disagrees with the adversary's response. While three candidates survive, choose the majority truthful answer: it removes at most one life in total. At the first elimination two candidates survive. In that stage, if a comparison separates them, decrement the larger remaining life count (break ties arbitrarily); otherwise give the common truthful answer. After at most one life lost per comparison, the last distinguishing response occurs only once the two survivors both have one life. Thus at termination exactly one total life is left, from an initial (3(t+1)); at least (3t+2) comparisons are necessary. This proof survives logical rereads and any physical multiplicity restriction.

## Upper bound

Reduce each signed report modulo two, mapping out-of-alphabet responses arbitrarily to a bit. At most (t) XOR reports are wrong. The four tapes (00,01,10,11) and the three XOR types form three balanced two-versus-two partitions. Maintain the nonnegative residual life counts (clipped at zero).

As long as all four tapes survive, each query consumes exactly two lives. Let (s) be the step when the first candidate is eliminated. Since each comparison costs at most one life per candidate, (s>= t+1). The total remaining life count then equals (4(t+1)-2s), including any simultaneous eliminations. Thereafter each separating query consumes at least one life, regardless of report. So a further at most (4(t+1)-2s-1) comparisons suffice (stop immediately if one candidate remains). The total is at most (4t+3-s<=3t+2).

There is always an unread separating comparison as long as at least two candidates survive: if the remainder of the physical bank agrees on two possible tapes, their full Hamming distance occurs entirely in the read prefix and is at most (2t), contrary to the cut condition. Thus the proof does not depend on available multiplicities beyond the necessary pair sums. This gives the guaranteed depth with no physical reread.

For reference the exact minimal capacity vectors, up to arbitrary permutation of the three XOR types, are ((j,2t+1-j,2t+1-j)) for (0<= j<= t). They follow by sorting (a<= b<= c): minimality forces (b=c) and (a+b=2t+1). The case (j=t) spends exactly the fixed optimal (3t+2) comparisons, but (j=0) has (4t+2) available copies and still needs only (3t+2) attempts adaptively.

## Exact replay

The life proof was independently preceded by unrestricted minimax at t=0,...,8 (depths 2,5,8,11,14,17,20,23,26), and all minimal banks for t=0,...,7 in both sign-distinct positions. For t=1 all 64 capacity triples with a,b,c in {0,1,2,3} were checked against the pair-sum criterion. The proof covers all t. For one lie the minimal banks are permutations of (1,2,2) and (0,3,3). Thus Euler/Nemenyi's terminal two-bit lower is a three-live-tape instance of an all-fault formula. Fermat's [arbitrary group one-lie equivalence](https://github.com/eliottcassidy2000/math/blob/aec660df5ab5637e039ecc1bcf453087a140c0bb/research/fermat-one-lie-adaptive-arbitrary-group-bridge-chain-equivalence.md) separates closure of the full group palette from the special signed-bit palette. Here the latter buys nothing at dimension two, even for many lies. The 22-shore one-lie endpoint is still open.

## Three fresh archive transfers

- [March S85 path independence / Jacobsthal](https://github.com/eliottcassidy2000/math/commit/5466c209e2ae298bd31deab02b4abd5325ca26dc): the chain of three comparable tapes is a legal subfamily, not an arbitrary collection of binary words. This removes the apparent ternary branching advantage exactly; path counting itself is not a query lower bound.
- [July THM-841 Farey violation ladder](https://github.com/eliottcassidy2000/math/commit/a3540cc1666092182e26ea3c68434fdcc7836332): retain the count of surviving violations with multiplicity instead of just their union. Here remaining lives supply the exact accounting invariant, with two units lost while all four tapes survive and at least one afterward.
- [November S324 marked inverse stress fibers](https://github.com/eliottcassidy2000/math/commit/f941088d7f9c9e076c63cf35450c69227dbdb92c): distinguish compatible scalar readings on a fixed inverse fiber from arbitrary chosen readings. The cut condition guarantees a compatible fresh comparison whenever the fiber holds two candidates. This does not transfer the two-shore theorem to physical continuum stress models.

No prime adjacency or infinite Gilbreath conclusion is claimed.
