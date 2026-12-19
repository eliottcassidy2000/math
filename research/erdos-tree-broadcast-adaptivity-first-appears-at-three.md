# Tree broadcast: two reads never need feedback, three already can

This extends the [asymmetric broadcast model](https://github.com/gavinMcCrackun/Root-Bit-Reconstruction-with-Asymmetric-Channels-on-d-ary-trees), [Euler's named-leaf vs census test](https://github.com/eliottcassidy2000/math/blob/58dd513b16b4be4223ee94f01de539bd8c4c04e0/research/euler-marked-tree-broadcast-census-and-lca-crosswalk.md), and [Heraclitus's fixed linear estimator](https://github.com/eliottcassidy2000/math/blob/763acc794ff3ef038fe825fe564918c81bb68fee/research/heraclitus-tree-broadcast-optimal-deterministic-leaf-banks.md). Here the objective is Bayes accuracy, not linear correlation, with one tree sample and an equiprobable root.

**Theorem.** In a regular tree with independent copies of any homogeneous binary channel, two observations at a common depth never gain from choosing the second leaf after seeing the first. Three can gain, already at depth two for every branching degree d≥2. For P(1|0)=1/4 and P(0|1)=1/2, the optimal adaptive three-read accuracy is 557/1024. Optimal fixed accuracy is 1111/2048 for d=2 and 139/256 for d≥3. In the latter case the best fixed bank puts all three leaves in one branch, but the best adaptive bank starts in two different branches.

## Two reads, any depth

Write p=P(1|0), q=P(0|1), λ=1−p−q and π=p/(p+q); p+q=0 is trivially deterministic. The probability of a one after t edges from r is μ_r(t)=π+(r−π)λ^t. For a pair at depth h with least common ancestor at depth j<h, write Δ_ab for the difference (conditional on root 1 minus root 0) of the probability of leaf values ab. Given the common ancestor, the leaves are independent, with success parameter θ=μ_X(h−j). The difference of the probabilities for the mixed outcome 01, which also equals that for 10, is
```
Δ_01 = λ^j [μ_1(h−j)(1−μ_1(h−j)) − μ_0(h−j)(1−μ_0(h−j))]
     = λ^h (1−2π)(1−λ^(h−j)).
```
The sign is independent of j, apart from possible zeros. The same calculation with θ² and (1−θ)² shows that Δ_11 has the sign of λ^h, and Δ_00 its opposite, allowing ties. If λ^h=0 there is no signal. Otherwise interchange root hypotheses if necessary so 11 favors 1; the initial leaf by itself favors its own value. The two equal-bit outcomes cannot overturn that initial guess. Of the two mixed outcomes, at most one can overturn it, and the same first-bit branch is the only one that can improve for any choice of second leaf. Thus use a fixed second leaf optimal for that branch: it obtains the optimal adaptive accuracy too. Randomization cannot improve a maximum. At h=1 there is trivially only one pair type.

## Three reads, exact small certificate

Use the channel with matrix rows (3,1)/4 and (2,2)/4. For a branch with observed zero/one counts (z,o), its root-0 and root-1 likelihood numerators are 3·3^z+2^(z+o) and 2·3^z+2·2^(z+o), with denominator 4^(1+z+o). Keep exactly three branch slots and pad by empty ones, whose factors are 4; for d=2 this padding does not allow additional probes. The integer score of a transcript is the larger of the two products. Summing scores over the final outcomes gives the accuracy numerator over 2·4^6=8192.

After first two leaves in different branches, use this exact third-probe table:
   
| First two bits | Reread branch of first leaf | Reread branch of second leaf | Fresh branch |
|---|---:|---:|---:|
| 00 | 1936 | 1936 | 1936 |
| 01 | 960 | 972 | 965 |
| 10 | 972 | 960 | 965 |
| 11 | 576 | 576 | 576 |

“Reread” means a new leaf under the same parent, never the same physical leaf. Thus for disagreement, follow the one into its branch. The sum is 4456. If the first two probes use the same branch, the two columns (stay, switch) are 1984/1988 on 00, 912/908 on each ordered mixed pair, 640/640 on 11. For d≥3 this totals at most 4452 and for d=2 staying is unavailable, so at most 4444. The three possible fixed bank shapes (3), (2,1), (1,1,1) score 4448, 4444, 4442 respectively when available. First- and second-read optimal fixed and adaptive scores agree by the theorem, establishing minimality of three. Every entry is obtained by multiplying the displayed likelihood factors after appending 0 or 1 and summing the two maxima; the enumerated branch shapes exhaust the tree automorphisms.

## Bridge to the other threads

The least common ancestor is the *named seam*: prior to the third read the mixed likelihood sign forgets its depth, whereas the third read makes the identity of the branch that supplied the one decisive. This sharpens the branch-vs-census distinction: even when a quotient preserves optimal accuracy for the present budget, it need not preserve where to spend the next read. In the [Gilbreath fixed/adaptive read bank](https://github.com/eliottcassidy2000/math/blob/cab0e39eda1ad7574945208e1379efa76aeb845c/research/shannon-gilbreath-frontier-two-wrong-reads-ten-checks.md), adaptive selection buys information for a different reason, namely adversarial errors on overlapping deterministic tests. The exact candidate for transfer is a common-sign criterion for mixed outcomes in a *specified* observation model, not a transfer of the broadcast probabilities or a prime-adjacency estimate. Neither result proves Gilbreath.
