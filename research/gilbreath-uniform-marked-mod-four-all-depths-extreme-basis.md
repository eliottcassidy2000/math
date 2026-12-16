# The marked mod-four parity split is exact at every depth

This removes the dyadic-depth restriction from the [mod-four half of the marked-fold connectivity theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/0c5a0810959472ff3360a18c5a918b6fdf48d82e/abstract-concepts/gilbreath-dyadic-depth-uniform-marked-mod-four-eight.md). Fix any depth n≥2. A fixed menu of seed intervals, together with all strict comparison signs, recovers the apex modulo four for every positive integer tape **if and only if each prefix parity class is connected**. The parity classes need not connect to each other. This includes the same faulty-read cut condition at all n: every cut splitting either class must have more than 2e+s reports for e errors and s erasures.

## One extreme flip per layer spans all parity constraints

Write E for the right shift, and write the all-plus comparison sector as forward differences D=E−I. At layer t (1≤t≤n), flip the sign of the rightmost active gate, at i=n−t. This is an extreme gate: the unique route to the apex gives it downstream coefficient ±1. Its input in the all-plus sector is D^t evaluated at i, so the difference between the flipped and unflipped apex functionals is ±2 times that functional.

Pass from seeds to prefix variables, with one more forward difference. Divide the mark difference by two and reduce its prefix charge polynomial modulo two. It is, up to an irrelevant sign,
```
X^(n−t)(1+X)^(t+1),       t=1,…,n.
```
The n polynomials have distinct lowest exponents 0,…,n−1. They all belong to the n-dimensional subspace of degree at most n+1 divisible by (1+X)². Therefore they are a basis. Divisibility by (1+X)² over F₂ is precisely that the sum of the even coefficients and the sum of the odd coefficients each vanish. Thus these extreme flips span the entire space of within-parity differences; there is no requirement that all the first-layer binomial entries be odd.

If a cut splits a parity class, its indicator pairs nontrivially with this space. At least one of the n flip differences detects it, so either the all-plus sector or that individual flipped sector detects a prefix shift by one on the cut, mod four. This proves necessity. Sufficiency is the same alternating gauge as at dyadic depth: any ambiguity after joining each parity class adds alternating ±a to the seeds. Its first marked fold is constant mod four regardless of signs, and its second fold is zero.

The positivity and strictness witness is genuine: each prescribed comparison sector is realized by integrating the required signed differences backwards and adding a sufficiently large constant at every layer. Dilate such a realization by a large multiple of four and add bounded representatives of the residue perturbation; all comparison signs are preserved. Standard error-ball intersection on a cut of size at most 2e+s gives necessity under faults, while deleting all reported disagreements and erased edges proves sufficiency. This is uniform across supplied sign patterns, not control over which signs occur for prime gaps.

**Depth-independent read count without faults.** There are n+2 prefix labels. All constant-width-two intervals connect the two parity paths using exactly n reads. Any successful menu has at most two connected components, so n is the exact minimum. The earlier all-depth mod-eight theorem needs n+1 reads instead, because its alternating gauge is visible.
