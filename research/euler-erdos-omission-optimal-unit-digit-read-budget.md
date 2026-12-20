# Exact minimum digit cost for deterministic valuation recoding

The [same-prime unit-digit register](https://github.com/eliottcassidy2000/math/blob/7cf703af84008de2b30b12920eb2f197e2744ce7/research/erdos-omission-exact-deterministic-unit-digit-recoding.md) realizes a desired label law from a uniform mixed-radix digit stream. Its interval construction is not always optimal in how many digits it reads. Here is the exact optimum over deterministic prefix rules, in the limiting uniform register.

Fix the input valuation bit and target probabilities w_1,…,w_k. Set N_0=1 and N_d=(p−1)p^(d−1) for d≥1. Thus there are N_d equiprobable depth-d prefixes. If D is the number of digits read, the sharp bound at each depth is
```
P(D>d) ≥ 1 − Σ_i floor(N_d w_i)/N_d.
```
One rule attains *all* of these bounds simultaneously, so the optimum expected number of digits is the sum of the right-hand sides over d≥0. If the digit of radix one at p=2 is omitted, simply delete that deterministic read from the cost.

For the lower bound, the prefixes already assigned to i by depth d are a set of complete depth-d cylinders and have total measure at most w_i. For the construction, at depth d assign exactly floor(N_d w_i) cylinders cumulatively to i. If b=N_d/N_(d−1), previous assignments account for b floor(N_(d−1)w_i) cylinders at the new depth. The desired count is never smaller, by the floor inequality. The sum of the required new cylinders is at most the unassigned supply, so assign them in any fixed order among the free cylinders. This gives a deterministic prefix rule. Its unresolved mass is less than k/N_d and tends to zero; all limiting label masses are correct. On the null set of indefinitely unresolved paths assign a fixed output.

The same construction uses at most k−1 unresolved cylinders at each depth, and at most p(k−1) newly assigned cylinders per depth. Thus the growing-modulus count bound in the linked note applies to it too: truncate at N_d comparable to X^(1/4), sum the new-cylinder error bounds, and assign the few unresolved cylinders arbitrarily. The normalized arithmetic error remains O_{p,k}(X^(-1/4)). This preserves both affine counting terms, not exact finite counts.

For example use p=3 and label probabilities (1/3,1/3,1/3). Every one of the two depth-one cylinders is unresolved; depth two offers six equiprobable cylinders and can settle all labels. At other probability vectors greedy allocation can also terminate some cylinders that the usual interval placement leaves straddling boundaries: for p=3 and w=(1/4,1/2,1/4), ordinary ordered intervals settle no depth-one cylinder, while the optimum settles one by placing the mass-1/2 label first. This is the synthetic deterministic recoding budget.
