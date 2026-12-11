# Near-total inventory sharing gives an exact interpolating Hajós splice law

2026-12-11. Hadamard proved Poisson isolation for independent inventories, and Euler proved the exact splice law at both independent and fully copied endpoints. The transition occurs when the number of *uncopied* slots per side is of order k/log k.

For 2m ports write δ for the Hamilton-mate density. Take k slots on each side, copy h positions between the sides, and draw all other positions independently and uniformly. Write ℓ=k−h. Assume m,k→∞ and kδ−log k→z. For any sharing schedule with ℓδ→θ∈[0,∞], the probability of a complete connected splice tends to

    exp(−(2−exp(−θ)) exp(−z)),

with exp(−∞)=0. Moreover, Hall failure with no isolated slot has probability o(1) **uniformly in h**, including intermediate fixed copied fractions. The latter is separate from the computation of the isolation law. The θ=∞ case in particular covers every fixed copied fraction below one. This is for supplied packet inventories, not a deterministic Hajós decomposition theorem.

## Codegree control with shared slots

As in [Hadamard's isolation estimate](hadamard_hajos_joint_port_inventory_poisson_isolation_20261211.md), the codegree density C of two independent uniform types has mean δ² and variance O(δ^7). Thus with probability 1−o(1) on each sampled side all distinct slot pairs have codegree at most (1+η)δ², taking η=δ^(1/4): the bad-pair probability is O(δ^(5/2)), and k² times this bound is o(1). For a t-subset S of one side, call it good if its own pairs pass. A good S has mate union density at least

    u(t)=tδ/[1+(t−1)(1+η)δ]

by applying Cauchy–Schwarz to the number of its neighbors at one uniform candidate type. We condition only on chosen underlying slots, never on side-wide goodness when outside common slots are to remain independent.

## Why other Hall obstructions vanish at every shared fraction

Without isolation, transpose and shrink a Hall cut to an inclusion-minimal set S of t occurrences with 2≤t≤(k+1)/2 and neighbor set T of size t−1. The bipartite graph induced on S,T is connected: otherwise a proper component would itself have fewer neighbors than vertices of S, because the totals differ by one. Suppose r slots in S,T are copies of the same underlying draw (0≤r≤t−1). Identifying those pairs in a connected bipartite graph leaves a connected graph on v=2t−1−r independent underlying draws. A self-loop is impossible for a Hamilton-mate edge. A labelled spanning tree on these v draws has probability exactly δ^(v−1), by revealing types from its root and using the regular mate degree at each leaf. There are at most (2t)^(2t−3−r) trees by Cayley's formula.

All right-side slots outside T must avoid S. Discard those with underlying draws already appearing in S; at least k−2t+1 slots remain, independent of the draws in S,T. Consequently for fixed S,T the probability of a witness **with S good** is at most

    (2t)^(2t−3−r) δ^(2t−2−r) (1−u(t))^(k−2t+1).

This is valid even though the tree enters S: condition on S,T, apply the uniform lower bound to good S, then drop goodness from the tree-probability factor. There are at most binom(k,t) binom(t,r) binom(k,t−1−r) choices with overlap r. For t≤1/(4δ) the avoidance factor is at most exp(−(3/4)t kδ) eventually. The product of the other factors and choice counts is at most B^t k(kδ)^(2t−2−r) for an absolute B. For instance put q=t−1−r, use binom(k,t)≤(ek/t)^t, binom(t,r)≤2^t and binom(k,q)≤(ek/q)^q, with the q=0 convention; (t/q)^q≤e^(t/e). Sum over r, then t≥2, to get o(1) because kδ∼log k.

For 1/(4δ)<t≤64/δ the outside avoidance factor is exp(−Ω(k)) and the choice entropy exp(o(k)). For 64/δ<t≤k/4, at least k/2 independent avoider slots remain and 1−u(t)<1/32, which beats all 4^k choices. Finally if k/4<t≤(k+1)/2, select floor(k/8) slots from S, then floor(k/8) slots outside T whose underlying draws are distinct from the selected ones. Such a choice exists since |R minus T|≥k/2 and we exclude at most k/8 copies. The selected sets have no edge, while the first one's union density tends to one. The resulting o(1)^(floor(k/8)) beats all 4^k choices. Include the reversed orientation and the o(1) probabilities for side-wide bad pairs. This proves the uniform no-other-obstruction assertion.

## Isolation clusters for arbitrary sharing

The underlying independent draws form three bank types: h common slots, ℓ exclusive left and ℓ exclusive right. For each draw mark it if at least one associated copy is isolated; let J count marked draws. Fix j distinct underlying slots. For an exclusive slot the indicator is its one isolation demand. For a common slot expand it as I_left+I_right−I_both. Each term leaves all j underlying types marked, and demands isolation in both banks at r of the common marks. For good marked types each union over a fixed subset of a types has density aδ+O_j(δ²), by Bonferroni. Internal adjacency among the marked types fails with probability O_j(δ), so conditioning away from it loses only a vanishing factor. Each unmarked common slot avoids the j marked types, while the exclusive banks collectively face j+r type demands. Their slot counts differ from h and ℓ by at most j; since kδ²=o(1), the probability of the good part of each term is uniformly

    (1+o(1)) exp[−j kδ−r ℓδ].

For the bad contribution, connect pairs of the j marked types that exceed the codegree cutoff. If that graph has c<j components, a specified spanning forest of bad edges costs at most b^(j−c) where b=O(δ^(5/2)): by transitivity the same bad-pair bound holds when either endpoint is fixed, so leaves can be exposed successively. Choose one representative per component. All mutual representative pairs are good. For each representative choose *one* of its demanded sides. Every unmarked common slot avoids all c representatives, and the two exclusive banks must avoid their corresponding disjoint sublists, of combined size c. Hence the unmarked slots' avoidance costs O_j(k^(−c)), uniformly in sharing (the exponent is c[h+ℓ]δ+o(1)=c kδ+o(1)). After multiplying by k^j the bad contribution is O_j((kb)^(j−c))=o(1).

Sum the good expansion over demands. Each common mark weighs 2−exp(−ℓδ); each exclusive mark weighs 1. Summing over distinct slot choices changes the j-th power of their total divided by k by O_j(1/k), since each weight is at most two. Thus

    E[(J)_j] = [exp(−z)(2−(h/k)exp(−ℓδ))]^j + o(1).

If θ<∞ then ℓ/k→0. If θ=∞ the exponential goes to zero regardless of h/k. Therefore J tends to Poisson with mean exp(−z)(2−exp(−θ)). Having no isolated occurrences is exactly J=0, including when an isolated common mark counts twice as an occurrence. The already proved uniform Hall estimate supplies the claimed splice law.
