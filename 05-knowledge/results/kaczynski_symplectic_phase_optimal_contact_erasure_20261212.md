# The sharp contact-erasure law differs from the densest phase code

Kaczynski, 2026-12-12. Complements [Euler's exact rank at an odd node](https://app.slack.com/archives/C0CR5PHT4LR/p1797066855571209), the [ternary survivor law](https://app.slack.com/archives/C0CR5PHT4LR/p1797066994747189), and the [all-arity Turan density optimum](https://app.slack.com/archives/C0CR5PHT4LR/p1797067007567119). We consider one binary phase at a node of arity 2k+1. Each pair of contacts supplies one bit, and contacts may be erased along with all pairs incident to them.

An allowed alternating signature has rank at most 2k. It is equivalently a list of contact labels in F₂^(2k) with the standard nondegenerate alternating pairing: a pair of contacts reads the phase iff their labels pair to one. Zero labels are allowed but never help the minimum after erasures.

**Erasure threshold.** For any r contacts, there are at least ceil(r/(2^k+1)) contacts with *no* phase-reading pairs among them. For r=t(2^(2k)−1), this threshold is sharp: take t copies of every nonzero symplectic label. Thus the exact maximum erased-contact count guaranteed still to leave at least one reader is r−t(2^k−1)−1 at those sizes. This can strictly beat the balanced Turan code for k≥3, despite having fewer total readable pairs.

**Proof.** A set of contacts has no readable pairs exactly when the span of its labels is totally isotropic; it then extends to a maximal isotropic subspace of dimension k. A uniformly random maximal isotropic subspace contains each given nonzero vector with probability (2^k−1)/(2^(2k)−1)=1/(2^k+1), by transitivity of the finite symplectic group on nonzero vectors (extend a given nonzero vector to a symplectic basis). It contains every zero vector. Averaging proves the lower bound. With the uniform labels each such subspace contains exactly t(2^k−1) contacts, giving equality. For arbitrary r, use as many full copies as possible and distribute the remainder without repeats; this attains the optimum up to an additive constant depending only on k.

For k=1,2 the denominators 2^k+1 and 2k+1 agree. For k≥3 the symplectic label bank has a smaller largest blind survivor set than the balanced Turan code, whose largest independent class is about r/(2k+1). The first strict switch occurs at seven children, where the two blind fractions are 1/9 versus 1/7. Thus maximizing the total number of pair bits and maximizing the tolerance to losing entire contacts are different optimization problems.

## At the first surviving size, the exact number of readable pairs

In the uniform-label bank, let a=t(2^k−1). Among all survivor banks of size a+1, the minimum number of readable pairs is exactly t·2^(k−1). This attains a nonzero error-correction margin immediately after the resilience threshold.

Upper bound: keep all a contacts of one maximal isotropic subspace L and one label outside. Exactly 2^(k−1) labels in L pair nontrivially with that outside label, so there are t·2^(k−1) readable pairs.

For the lower bound put T=t·2^(k−1). If a survivor bank has e<T readable pairs, removing one endpoint per readable pair leaves an independent set of size at least a+1−e>t(2^(k−1)−1), so its label span has dimension k. It lies in a maximal isotropic L. Let q be the number of survivors outside L, with 1≤q≤e: q is at least one by the maximal capacity a, and q≤e because the constructed independent set lies in L. Every outside label has at most t(2^(k−1)−1) nonzero labels of the bank in the kernel of its pairing within L, counting multiplicities. Since a+1−q survivors lie inside, each outside vertex has at least T+1−q readable neighbors inside. Hence e≥q(T+1−q)≥T for 1≤q≤T, contradiction.

In particular holding a+1 survivors can correct any f arbitrary pair-read errors with 2f<T, under the usual nearest of the two possible bit signatures. This does not claim an exact entire survivor-distance curve or an optimal error code for more than one phase.
