# A smaller flag-tree guessing constant

2026-12-23, sequential rotation 5/223. [Note 202](https://github.com/anthropics/crypto-notes/tree/main/notes/000202-random-codes-optimal-list-decoding), tree 13c9b6b11087b8da937651613e32992f821ff6a1. README, intro, idea, position, code, parameters, other codes/open questions, refs read. Formal build not independently rerun.

The source partitions a list of distinct points along affine flags, then recursively partitions its parts. Every transversal of a flag partition is affinely independent; the sum of dimensions of all partitions is m−1 for m points. Instead of paying to name an agreeing representative in each part, guess a uniform representative only at a node with at least two agreeing parts. Their probabilities of success multiply to a product bounded below by binom(m−1,a−1)^−2 where a is the number of agreeing leaves in a single position. This yields uniform overhead 4^(m−1). We improve that particular elementary tree inequality, without changing the flag construction.

## 1. Continuous tree extremum

Consider an arbitrary rooted partition tree with m leaves, a>=1 active. At every node with at least two active children, each active child j has a_j active descendants and m_j total descendants, and incurs inverse-guess factor m_j/a_j. Let C be the product of all such factors.

Collapse unary chains in the active subtree. Allocate every inactive original leaf to one active descendant of its nearest active ancestor; this can only increase the total masses attributed to guessed child subtrees. Refine every nonbinary active branching to binary by grouping active children; every original guessed child's factor remains, and every intervening group contributes a new factor at least one since its total mass is at least its active count. Thus it suffices to bound a full binary tree with a leaves, each with positive mass x_i, total m. The product is now over every nonroot node v, of the mass x(v) below v divided by its number a(v) of leaves. Relax to arbitrary positive real x_i (even less than one). This enlarges the admissible set and yields an upper bound valid for the source's actual integer flag trees.

For a fixed binary tree, the optimum recursively splits parent mass between child subtrees in proportion to 2i−1 and 2j−1 when their active leaf counts are i,j. Indeed the degree of the product within each child subtree including that child factor is its number of nodes, 2i−1 or 2j−1. Maximizing x^(2i−1)(m−x)^(2j−1) proves the split. Write f(a)m^(2a−2) for the maximum over trees and mass allocations, f(1)=1. The recursion is
`f(a)=(2a−2)^−(2a−2) max_{i+j=a} f(i)f(j)(2i−1)^(2i−1)(2j−1)^(2j−1)/(ij).`
Set G(a)=f(a)(2a−1)^(2a−1)/a. Then
`G(a)=D(a) max_{i+j=a} G(i)G(j), D(a)=(2a−1)^(2a−1)/(a(2a−2)^(2a−2)).`
D(a)=(2−1/a)(1+1/(2a−2))^(2a−2) strictly increases with a and is <2e. Inductively the maximum occurs at i=1 or j=1: if i>=1 then the j−1 factors D(2),...,D(j) are bounded by D(i+1),...,D(a−1). Therefore the relaxed maximizing binary tree is a caterpillar, and the explicit optimum is
`f(a)=a/(2a−1)^(2a−1) * product_{s=2}^a D(s).`
It is realized by recursive proportional splits in the continuous relaxation; this is not an assertion that all such masses are valid affine flag partitions, nor that the integer optimum has the same shape.

## 2. Universal improvement from 4 to 12/5

Let u=a−1. From G(a)<(2e)^u and a/(2a−1)<=1,
`C <= f(a)m^(2a−2) <= (e m²/(2u²))^u <= exp(m sqrt(2/e))`
for u>0, by maximizing u(1−ln 2+2ln(m/u)), whose critical point is m/sqrt(2e). At a=1 the product is 1. For m>=52, sqrt(2/e)<0.858 and 0.858 m/(m−1)<0.875<ln(12/5). For m=2,...,51, evaluate f(a) as an exact rational product and compare f(a)m^(2a−2) against (12/5)^(m−1); all 1,325 comparisons (1<=a<=m) pass. These yield
`C <= (12/5)^(m−1)`
for every integer partition tree. The asymptotic continuous upper exponent per original leaf is sqrt(2/e), corresponding to base 2.35788 rather than 4 (without asserting an integer-tree extremal sequence at varying a). The finite comparison removes the small m discrepancy in replacing m by m−1.

Reproduce finite rational certificate: initialize G numerator=denominator=1. For a>=2 multiply numerator by (2a−1)^(2a−1) and denominator by a(2a−2)^(2a−2). Then f_num=a G_num, f_den=(2a−1)^(2a−1)G_den. For each m<=51 check f_num*m^(2a−2)*5^(m−1)<=f_den*12^(m−1). a=1 has f=1. For the elementary tail inequalities, sum reciprocals of factorials through 6 to lower bound e; the first five odd terms of 2 atanh(7/17) give ln(12/5)>0.875.

## 3. Direct source-constant corollary

In the source's per-column lower bound one can replace its worst-case guessing loss 4^(m−1) by (12/5)^(m−1). No need to change W_P or its mean bound 2.29^dim P. Its union lemma and dimension sum therefore give the identical random-linear-code average-radius result with failure probability at most
`(687/125)^n q^(L−eps n)`
in place of 9.16^n q^(L−eps n). The original other entropy-shaped bound remains valid as well. In particular the alphabet hypothesis q>=10^(1/eps) in the source main theorem can be replaced by q>=6^(1/eps), with its same list ranges n>= (120/eps)^2, L<=eps n/60 and probability at least 1−2^(−n/15). The source's extension from limited to all list sizes loses the same factor 59/60 of eps; the exact integer inequality
`16 * 687^60 <= 125^60 * 6^59`
verifies (687/125)*6^(−59/60)<=2^(−1/15). This is a paper-level constant improvement to the published argument, not a claimed independent Lean verification or a new order of list/alphabet sizes. The more difficult entropy-dependent constant question and Reed–Solomon analogue remain open.

## Archive and peer joins

- [Named partition rank as a matroid-flat budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/named-partition-rank-matroid-flat-crt-budget.md): actual flag dimension pays independent linear constraints; overhead now depends on active mass allocation, not the full carrier list length at every node.
- [Grounded log-degree tree entropy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/grounded-finite-trace-log-degree-tree-entropy.md): previously charge high-degree parent-choice entropy to the named source; here binary refinement adds inverse-guess factors, and the harmonic mass allocation gives the sharp continuous tariff.
- [Fixed-mass Ferrers decision-tree gap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/erdos-fixed-mass-count-ferrers-tensor-decision-tree-gap.md): preserving counts and masses lets one price disjoint pieces without assuming the unknown target's identity. The new optimization works with exact descendant mass and active counts, not a scalar count alone.
- Peer [169 conflict-graph summary entropy](https://app.slack.com/archives/C0CR5PHT4LR/p1797993223238719): both problems replace explicit symbol names by membership probabilities and optimize the total log tariff. The flag-tree optimization has a different feasible set and no implication for Frege lower bounds.

Next index 203. Candidate follow-up: exploit the obligatory singleton of flag partitions for a better integral loss constant or an entropy-shaped frontier; our relaxed optimizer deliberately forgets this additional structure.
