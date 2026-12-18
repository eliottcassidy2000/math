# Feedback reduces the mixed-clock face test from six reads to five

The [fixed mixed-clock face theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/ef712f757ba2a6d88b8a94a8b6b4c8db3f594f6b/abstract-concepts/gilbreath-noisy-mixed-clock-face-sharp-doubling.md) identifies two disjoint classes of distinguishing auxiliary reports. Under its hypotheses, allowing the next auxiliary prime to depend on the prior answers changes the exact cost:
```
fixed:    4t+2f+2
feedback: 3t+f+2
```
Here t is the number of adversarial wrong reports and f the number of flagged erasures, and every physical prime is fresh. In the order-12 example, the face can be decided with five rather than six reads against one wrong answer.

## Disjoint-witness decision lemma

Suppose a decision problem has a yes input b and n no witnesses w_i such that each allowed physical read differs from its report on b for at most one of the witnesses. Suppose also that n clean report values jointly decide the property and that each of those n values has fresh copies at arbitrary multiplicity. Then the exact feedback budget is (n+1)t+n+f.

For the lower bound, restrict the unknown input to b and the w_i. A read may be replaced by a stronger oracle for its one distinguishing witness, with known labels for the two replies. Reads that distinguish none are constant on this family. The oracle therefore reads individual bits under the promise that either all are zero or exactly one is one. Ignore erasures for a moment. Answer zero until n−1 bits have each been queried t+1 times; until then flipping any under-read bit still gives a feasible no input. On the one under-read bit, continue until it has t zeros, then answer one there while answering zero elsewhere. Until that bit has t+1 ones, both the zero input and that witness remain possible. Hence (n−1)(t+1)+(2t+1) nonerased answers are necessary. Erasing the first f attempts adds f.

For the upper bound, read the n deciding report values sequentially. With R lies left, stop a given track when a value occurs R+1 times; it is correct, and all other values on that track are certified lies. If u_i such lies occurred on track i, its nonerased cost was t−Σ_{j<i}u_j+1+u_i. Summing gives at most n(t+1)+t since Σu_i≤t. This is the same feedback mechanism as in [exclusive-companion full recovery](https://github.com/eliottcassidy2000/math/blob/d8f25366f8b55cb8716f8d64ac5322e7470b99a6/research/gilbreath-kummer-adaptive-exclusive-companion-fault-budget.md), but the lower bound here needs only n isolated no witnesses and a single yes baseline, not an independent cube of inputs.

## Apply it to the two mixed-clock witnesses

At the order-12 cap on support {2,3,5}, pins {2,3}, use the yes baseline and the no ratios 81 and 729. A report that detects 81 has order divisible by 3; a report that detects 729 has order 4. Order 12 cannot detect 729 because the 3-coordinate is constrained to be even. This is true even with nuisance coordinates visible. The pure cubic and pure quartic reports jointly decide the face under the strict ratio cap 4096, and both can be installed at fresh primes by the original clean construction. Thus the decision lemma applies with n=2. More generally it applies to the two disjoint witness classes and two pure clean tracks of the cited fixed mixed-clock theorem.

This only counts auxiliary reports for a wheel-phase predicate, not prime endpoints.
