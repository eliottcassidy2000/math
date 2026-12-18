# Exact adaptive fault budget for the height-18 prime menu

The [global height-18 certificate](https://github.com/eliottcassidy2000/math/blob/de501453845f17a9492386751877b05d68f472cd/research/gilbreath-affine-height18-global-prime-menu-faults.md) has twelve mandatory singleton failure sets and three residual minimal sets {19,53}, {19,71,113}, {47,83}. A truthful report answers whether the proposed signed drift passes a named prime. A repeat means a new report with its own opportunity for error, counted against a common allowance. The goal is to decide whether an unknown proposed signed drift is the designated winner, not decode an arbitrary rival.

Using the [adaptive multicover theorem](https://github.com/eliottcassidy2000/math/blob/79775b78b7478fdcda1b9d63d25ac763d76136fe/research/singleton-target-adaptive-multicover-errors-erasures.md), the exact budgets for t lies and e flagged erasures are
```
adaptive = 15t+e+14;     fixed = 28t+14e+14.
```
Indeed B(k)=14k: the singletons require twelve independent allocations of k; the two sets involving 19 cost at least k together and can both be covered by repeating 19; and the disjoint pair {47,83} needs k. This is the entire multicover, not just its large-k slope. More constructively repeat the currently planned prime until it passes, rejecting at the (t+1)-st failed report, and accept once each selected prime has t+1 delivered passes. At most t failed and e erased reports add to the target acceptance path. The indistinguishable rival on the all-pass branch from the linked theorem proves the matching lower bound.

With no repeats the twelve singleton rows also rule out **adaptive** robustness to even one erasure or one lie, not just fixed robustness: choose a rival differing on one mandatory prime, and on the only opportunity to read that prime erase the report or change the rival's bit to the target's bit. At every other prime both truths agree. This reasoning concerns the bounded smooth-drift verifier's witness bank, not noise in actual prime enumeration.
