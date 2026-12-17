# Count the bit-optimal two-root banks and their sharp preselection deletion cost

This uses [Shannon’s closed bit/height tradeoff](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2133579b481f11bb0bcbb05bb7eeeaafff8c0719/sources/project03-dyadic-two-root-singleton-bank-bit-height-closed-form.md) and the [two-root Kraft law](https://github.com/eliottcassidy2000/math/blob/a35c06fc47befcacaa48a416e01d398d52767014/research/project03-two-root-optimal-heterogeneous-precision-kraft-law.md). Fix opposite-mod-4 roots with finite B=v₂(x+y)>=2, shortest bank size N=d+1>=4, and a finite arbitrary set of available nonnegative times. We count precisely the assignments at the unrestricted shape-specific minimum bit charge; “destroy” below means destroy this bit optimum before choosing times, not destroy recovery at a larger bit charge.

## Counting at any height or after any named deletions

For n leaves in a binary residue subtree set k=floor(log₂ n), w=n−2^k. For each depth-k class i let A_i and B_i be the numbers of available times in its two children at depth k+1. Use the local depth relative to the parity root when working within one parity. Define
```
C(n) = [z^w] product_i (A_i+B_i + z A_i B_i).
```
This is the exact number of bit-optimal time-and-precision assignments for that subtree. A minimum-length prefix tree has lengths k and k+1, and exactly w of its depth-k nodes split. One way to see why equality forces the balanced lengths is that convexity of 2^(−length) makes the balanced depth list minimize the Kraft sum at a fixed total depth. At the minimum total the balanced list has Kraft sum 1; any unbalanced list would exceed 1 and cannot be a code. Since the code is complete, each depth-k node is occupied. An unsplit node chooses one time from either child; a split node must choose exactly one from each child. These are precisely the two terms of each factor. Once the times and split nodes are named, the assigned shortest cylinder at each leaf is unique.

At the no-clean bit charge use C(N) in the whole tree. At the one-clean charge, multiply the subtree count C(N−1) in each parity by the number of times in the opposite parity, and add the two choices of orientation. If the bit charges tie, the two counts add because their clean-read counts differ. A zero count means this charge cannot be attained on the supplied physical set. The counting formula avoids running the full bit-cost dynamic program when only the global optimum is in question.

## Cheapest attack on a strict optimum

In a single subtree the optimum is possible exactly when every depth-k node has a time and at least w nodes are pair-capable (both children nonempty). Let P be the number of pair-capable nodes. From a board that admits the optimum, the exact least number of deletions that destroys it is the smaller of
```
min_i (A_i+B_i),
sum of the P−w+1 smallest min(A_i,B_i) among pair-capable nodes.
```
Treat the second option as infinity if w=0. These are precisely the two failure modes: empty a required node, or make too few nodes split-capable by wiping a child in each of enough different nodes. Different nodes have disjoint time sets, so the lower bounds add sharply and the cheapest construction realizes each.

If no-clean is the unique bit-optimal shape, use this formula directly. If one-clean is uniquely optimal, destroy the balanced cost in both parity subtrees independently, or remove one entire parity (destroying both orientations because one side supplies the clean read and the other the nonclean leaves). Thus the exact cost is min(number of even times, number of odd times, sum of the two subtree attack costs); an orientation already impossible has subtree attack cost zero as long as both parities are present. The tie-case count above remains exact; the joint tie-case attack is not given by taking the cheaper of the two individual shape attacks.

**Worked deadline.** Use N=4 and B>=3, so one-clean is strictly cheaper. In the pool 0,...,11 each parity has six times. Within each parity the two parents both have child capacities (2,1); to choose three nonclean reads one parent must split. The polynomial coefficient gives 12 nonclean assignments per parity, hence 144 optimal banks overall. The cheapest attack costs two deletions on each parity (one smaller child from each parent) or six to empty a parity, so the sharp answer is four lost time slots. This concerns loss of the minimum bit budget at a fixed deadline, not fault decoding on a particular already-chosen bank.
