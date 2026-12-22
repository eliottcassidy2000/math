# Two oblivious erasures on the tight three-complement circle: exact randomized budget

Extend [Heraclitus's one oblivious erasure theorem](https://github.com/eliottcassidy2000/math/blob/e1650026a66627a0ccd1e00699c413b016d067dd/research/heraclitus-a000568-circular-erasure-randomized-exact-and-mixed-slack.md). On n=2m cyclic registers, each physical read is the width w=m+1 window beginning at its named start. All n windows available, no rereads, at most two erased physical names fixed before private randomness, announced erasures, zero-error reconstruction. Singleton alternatives on a common baseline force covering every register. Exactly two successes can cover, and the three possible complements of start a are a+m−1,a+m,a+m+1 mod n.

**Theorem.** For m≥4 the exact worst-input minimax expected attempts are
    2 + [4 + max(4/m,1/2)]/(2m).
Equivalently 2+2/m+2/m² for 4≤m≤8, and 2+9/(4m) for m≥8. The small cases are m=2:10/3, and m=3:14/5. Thus the uniform two-fault lower bound 2(n+1)/(n−1) is not sharp at this tight slack once m≥4; there is a new kink at 16 registers. This is an oblivious-fault/private-coins expected budget, not an online-erasure worst depth theorem.

## Reduce the optimization to two physical successes

For any rotationally invariant adversarial distribution on fixed fault pairs, it suffices to consider strategies that finish after two successful reads. Once one success is obtained, there are exactly three possible complement readers. At most two fault names remain, and deleting previously queried faults leaves enough candidates. Testing the remaining candidates in a uniformly random order has expected additional attempts ≤2 (with 3 remaining candidates and 2 faults the mean position of the sole success is 2; fewer remaining faults only help). Therefore some deterministic complement order has expectation ≤2 for the conditional law. Any first noncomplement query requires at least two further attempts regardless of its answer, since it cannot complete the cover. Recursively replace such actions by an optimal complement order, without increasing Bayes cost. After both faults have been seen, choose any clean completion. This replacement is required only for Bayes lower bounds; the explicit upper policies all use exactly two successes.

By rotation fix first query 0. A deterministic reduced policy consists of:
- if 0 survives, order the three complement starts, stopping at the first that survives;
- if 0 is erased, choose a fresh pivot j; if it survives, try k∈{j+m−1,j+m,j+m+1} excluding 0. On a further fault complete with any available complement. If j is erased, both faults are spent and choose any two clean covering windows.

Let r be the cyclic distance of the fixed erased pair. Under a uniform rotation of a policy write its expectation as
    2+(4+g_r+b_r)/n.
Here g_r is the difference from the first-good branch: subtract 1 at the distance of its first complement (subtract 2 at the antipodal distance m), and add 1 at the distance between its first two complement choices. The first subtraction says the first queried window itself was erased instead; the added term is the event both first complements were precisely the erased pair. The second branch contribution b_r counts the distances of j and k from 0, once each, doubled if equal to m (because a fixed antipodal pair has two equivalent rotations). These statements are direct counts over the n rotations, including two occurrences of a first-query failure.

The possible g vectors have only the following relevant choices:
    G0: +1 at r=1, −2 at r=m (middle complement first);
    G1: +1 at r=1, −1 at r=m−1 (side then middle);
    G2: +1 at r=2, −1 at r=m−1 (opposite sides first).
The B pair has distances a,b in [1,m] with a+b∈{m−1,m,m+1}. To see this, opposite signed placements have cyclic separation a+b or n−a−b. Same signed placements can only differ by m−1, giving the already covered (1,m). Conversely choose j=a,k=n−b, which are named complements. This yields b_r=1 at each chosen distance (or 2 for each occurrence of m).

## Sharp lower via two different oblivious distance laws

For m≥4 choose a random distance, then uniform rotation of a corresponding pair. First law: distance 1 and 2 each has probability 2/m; distances 3,...,m−2 each 1/m; distances m−1,m zero. These sum to one (including empty middle range at m=4). Every G vector costs exactly 2/m in expected correction. Every B pair costs at least 2/m: two far distances cannot be complements; a far distance requires its partner in {1,2}; otherwise both partners each have weight ≥1/m. Thus any strategy costs at least 2+(4+4/m)/n.

Second law: distances 1,2 are equally likely, all others zero. Every G vector costs exactly 1/2, and every B pair costs nonnegative. Hence lower 2+(4+1/2)/n. These apply to all deterministic policies, then random mixtures, since the first-step reduction was justified for each Bayes law. The maximum of the two lower bounds is the claimed value.

## Exact mixtures attaining both regimes

For m≥4 use G0 and G2 with probabilities 1/2 each; independently use the following B pair distribution. Write (a,b):weight.

| m | B pair mixture |
|---:|---|
|4| (1,4):1/2; (2,3):1/2 |
|5| (1,5):3/10; (2,4):3/10; (3,3):2/5 |
|6| (1,6):1/6; (2,5):1/6; (3,4):2/3 |
|7| (1,7):1/14; (2,6):1/14; (3,5):4/7; (4,4):2/7 |
|≥8| (3,m−2):1/2; (4,m−3):1/2 |

Every indicated pair has sum in {m−1,m,m+1}. Take a uniform independent cyclic rotation of both choices. In the first four rows, each r≤m−2 has expected correction exactly 4/m, and the two far distances have nonpositive correction. For m≥8 each near distance has correction at most 1/2: the four B distances are distinct and outside {1,2}. At least one has positive correction 1/2. The far distances again have nonpositive correction. Thus the optimum is attained. Fewer faults cannot create a worse mean: no-fault costs2, and exactly one fixed fault hits the two-name no-fault sequence with probability2/n and costs one extra attempt.

For m=3 use G2 always and B=(1,3),(1,2),(2,2) with probabilities 2/5,2/5,1/5, giving correction 4/5 on all distances and mean14/5. The uniform-two-fault lower is exact here: revealing fresh names samples without replacement so the second success has mean position 2(n+1)/(n−1). For m=2 every two distinct windows cover; uniformly sample until two successes, giving 10/3 against every fixed pair. The same without-replacement lower works.

## Exact replay

Verified 1,391,618 literal rotated policy/fault cases for m=3,...,80, using integer numerator weights (denominators 2 for G and 2m or 5 or 2 for B). All paths required two successful complementary windows, no name repeated. The maximum expected sums equal the formula by exact integer cross multiplication. Examples n=8,10,12,14,16 give 21/8,62/25,43/18,114/49,73/32 respectively (the 43/18 value is 2.388888..., and 114/49 is 2.32653...). At n=18 the value is 9/4.

## Three fresh archive routes

- [Pascal–Hermite staircase hypergeometric ensemble](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/research/lagrange-staircase-pascal-hypergeometric-hermite-ensemble.md) distinguishes the exchangeable count law from pointwise addresses. Uniform erasures give negative hypergeometric stopping, but distance laws defeat that lower bound.
- [Shared-edge cycle randomized one-erasure budget](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/research/shared-edge-cycle-randomized-one-erasure-exact-budget.md) prices uniform rotation of a named fault. Two faults require mixing two separate phase histories instead of relying on one orbit of fault pairs.
- [Gilbreath one-unit adaptive interval erasure threshold](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/research/riemann-gilbreath-one-unit-interval-adaptive-erasure-threshold.md) retains the physical choices for the same surviving interval. Here those are the three complement windows; two erasures can force one, and private random choices balance their distance charges.

Synthetic circular register observer, not an unmarked tournament or prime-adjacency theorem.
