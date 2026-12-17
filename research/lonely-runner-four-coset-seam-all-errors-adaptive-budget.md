# Exact adaptive physical seam budget for all error counts

For the [four-coset physical fourth-cell problem](https://github.com/eliottcassidy2000/math/blob/b14a5298c6064b0ed5106bb61d9cbcb84e436f8a/research/lonely-runner-four-coset-seam-adaptive-four-probes.md), the exact adaptive budget is **5e+4+s** with at most e wrong replies and s flagged erasures, with physical rereads allowed. This holds for both decision signatures and integer count signatures. The earlier [noisy replay](https://github.com/eliottcassidy2000/math/blob/05b3321049e3df265465127f5d7002741c1f2420/research/lonely-runner-four-coset-adaptive-physical-seam-with-one-error.md) obtained the lower bound and checked attainment through e=5 at s=0. The upper bound below covers all e and s without a search. It uses the shared error budget across the tree, not an independent majority budget at every node.

## Repeat-until-certification compiler

Given any deterministic truthful physical-query tree of worst-case depth d, replace each node by repetitions of that node's physical query. As soon as one value has appeared e+1 times, follow its branch. Flagged erasures contribute no value. Any certified value must be true: a false one would already require e+1 wrong replies in the entire transcript. Each completed node consumes exactly e+1 matching reports and possibly extras, and every extra is a wrong or erased reply. Along the entire computation there are at most e+s extras, **not** e+s extras per node. Thus the new worst-case depth is at most

    d(e+1)+e+s.

This works for any answer alphabet and does not require knowing where earlier errors occurred. In particular the two truthful seam trees both have d=4, giving 5e+4+s. Every read is one of the original physical cells; no linear or coded query is introduced.

## Lower bound with the same budget

Ignore the first s probes by always giving a flagged erasure. Now answer zero. The four alternative rows supported on the disjoint groups {00,22}, {11,33}, {01,23}, and {03,12} have constant nonzero output on their support, and the zero row is also present, for either target. On the truthful-zero transcript the policy must query each support e+1 times or its corresponding alternative can counterfeit all those answers. At the first prefix that meets all four quotas, flip the last report to the alternative value for that group. That alternative has used e errors on the earlier zero answers; the zero row has used just one. Answer truthfully as the alternative afterward. Another e probes on its support are needed to exclude the zero row, regardless of what other probes are made. This gives s+4(e+1)+e, with e=0 following directly from the four clean quotas.

More generally, a clean depth-d instance with a baseline and d alternatives on disjoint difference supports has exact d(e+1)+e+s. The support condition is sufficient, not a characterization of when an arbitrary decision tree pays this price.

This is a statement about repeatable physical probes of the frozen finite seam. It neither repairs a nonrepeatable read at minimum distance one nor settles the unbounded runner problem.

## Concurrent results

[No-extra-erasures all-error proof](https://github.com/eliottcassidy2000/math/blob/da643a396318deaea597eb49903fad74d5ea1767/research/lonely-runner-four-coset-adaptive-physical-seam-with-one-error.md) independently uses the same global-budget compiler. [Mixed-fault fixed-bank classification](https://github.com/eliottcassidy2000/math/blob/59262a3b33a88de659623487e286e754965289b6/research/lonely-runner-four-coset-mixed-fault-exact-all-budgets.md) independently obtains the mixed adaptive formula and additionally prices distinct fixed-cell costs.
