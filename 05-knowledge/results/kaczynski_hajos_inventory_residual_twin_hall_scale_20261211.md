# The first residual Hall obstruction is a twin pair at scale log²(k)/k

2026-12-11. Euler's concurrent isolation-window proof and [Hadamard's Poisson isolation theorem](hadamard_hajos_joint_port_inventory_poisson_isolation_20261211.md) identify the splice limit. Here is a sharper statement in the same independent uniform model. Suppose k δ−log k→z, where δ is Hamilton-mate density. Then

* Hall failures without an isolated packet or a twin pair are **o(k δ²)**.
* The expected number of twin pairs (counting both sides) is (1+o(1)) e^(−2z) k δ². Thus the probability of a Hall failure without an isolated packet is at most (1+o(1)) e^(−2z) k δ².

A twin pair means two occurrences each having exactly one neighbor, which is the same opposite-side occurrence. A probability asymptotic jointly with no isolates is not claimed: the mean alone does not establish either rarity of multiple twins conditional on one or its joint probability with the isolation process.

## A whole-side quadratic budget is cheaper than a uniform accuracy demand

Write C(a,b) for codegree density of two independent types, η=δ², and use E C=η, Var(C)=O(δ^7), by the matching spectrum. For a sampled side form the off-diagonal matrix E with entries C(a,b)−η and zero diagonal. Its expected squared Frobenius norm is O(k²δ^7)=O(δ^5 log² k). By Markov, with probability 1−o(kδ²) its norm is at most δ^(19/10), since the failure bound is O(δ^(6/5) log² k). Separately, every individual codegree is at most (1+log k)δ² except on an event of probability O(k²δ³/log² k)=O(δ)=o(kδ²), by Chebyshev and the variance estimate. Use these two good events on the conditioned side only.

For a set of t occurrences on a good side the union density u is bounded by the first two moments of its contact count:

    u ≥ tδ/[1+(t−1)δ+δ^(9/10)].

In fact the total deviation in the ordered pair codegrees is at most t times the Frobenius norm by Cauchy–Schwarz. Thus the large-set expansion keeps its usual scale even though the individual codegree cap was relaxed by a logarithm. The probability that one opposite-side draw has two or more neighbors in the set is at most binom(t,2)(1+log k)δ².

## Removing every larger witness to smaller order

Shrink any Hall witness, transposing to the other side if necessary, to an inclusion-minimal set of size t≤(k+1)/2. Its neighbor set has t−1 occurrences, and each of them must touch it at least twice. Without isolates or twins we have t≥3. For given choices of S,T with these sizes, conditional independence of the opposite-side slots gives the upper bound

    [binom(t,2)(1+log k)δ²]^(t−1) (1−u)^(k−t+1).

For 3≤t≤1/(4δ), the avoidance factor is at most exp[−(3/4)t kδ]. Summing over binomial choices bounds this range by

    sum_(t≥3) (k/t) C^t [(1+log k)(kδ)²]^(t−1) k^(−3t/4)
       = O(k^(−5/4) log^6 k) = o(kδ²).

The usual two upper ranges retain their exponentially small bounds: for 1/(4δ)<t≤64/δ the union density is bounded away from zero and there are exp(o(k)) choices; for 64/δ<t≤(k+1)/2 the nonneighbor fraction is at most 1/32 and there are at most 4^k choices. Add the two orientations and the probabilities that the conditioned side was not good.

## Exact leading twin mean

For a fixed pair of left occurrences and one marked right occurrence, the probability of being a twin pair is

    E[C (1−2δ+C)^(k−1)].

This follows by requiring the marked right draw to hit both and all other right slots to hit neither. Set A=(1−δ)². Dividing the expression by A^(k−1), the factor accompanying C is at most exp[t(C−δ²)] with t=(k−1)/A. Its unweighted expectation is 1+o(1) by the same centered exponential-moment estimate as in Hadamard's isolation proof (the Jensen lower bound applies to the original power). The error of replacing C by δ² is at most E|C−δ²|·exp(tδ)=O(δ^(7/2) k)=o(δ²). Thus the displayed probability is (1+o(1))δ² k^(−2)e^(−2z). There are 2 binom(k,2) k choices, proving the mean. Markov's inequality and the larger-witness estimate give the advertised upper bound.
