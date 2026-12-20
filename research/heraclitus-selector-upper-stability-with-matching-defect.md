# Constructive stability at the upper selector extreme: keep the matching defect

[Kaczynski’s sharp triangle-controlled survival bounds](https://github.com/eliottcassidy2000/math/blob/e5ec0b1e9942cdc401c9b72c4d8869e8a1a3e9db/research/gilbreath-regular-critical-cores-sharp-survival-triangle-gap.md) and [Euler’s balanced cut at the lower extreme](https://github.com/eliottcassidy2000/math/blob/685248912ff172413bf5e33a3846e51b36e5fa8d/research/euler-selector-triangle-gap-balanced-cut-stability.md) have an upper-end companion. It recovers an actual balanced, degree-preserving template and identifies exactly which cross-edge information a triangle count forgets.

Let J be the **complementary** core, k-regular on 2k named sites. In the original last-pair graph, Euler’s high-survival template is K_(k,k) with a perfect matching removed; in J the corresponding template consists of two k-cliques joined by one perfect matching. Choose any balanced partition X,Y. Write d for the number of missing internal edges of X. Degree regularity implies the same number d in Y and exactly k+2d cross edges. Let ν be the maximum matching size in the existing cross graph and h=k−ν.

**Exact edit distance for this partition:** the minimum number of edge insertions or deletions to obtain the regular high-survival template respecting X,Y is

```
4d + 2h.
```

Fill the 2d missing internal edges, take a maximum existing cross matching, and complete it to a perfect matching by pairing the unmatched vertices. The cross graph has k+2d edges, the target matching has k, and their possible maximum overlap is ν. Therefore the cross edit count is 2d+2h, proving optimality as well as the construction. Degrees and triangle counts alone do not determine h for a prescribed partition.

Every vertex has at least one cross neighbor (only k−1 internal neighbors are available). If a left set S attains Hall deficiency h=|S|−|N(S)|, then the cross degrees of vertices in N(S) sum to at least |S|. The excess of these degrees above 1 is at least h, and the total excess on the whole right shore is 2d. Thus h≤2d, and **at most 8d edits** suffice with no further hypothesis.

## The upper triangle gap constructs the partition

Let T be the triangle count of J. Choose a vertex v having at most the average missing-neighbor-edge count, and put X=N(v). This is a balanced shore. Then

```
d ≤ binom(k,2) − 3T/(2k).
```

Together with the matching correction this gives a labeled template within 8[binom(k,2)−3T/(2k)] edits. The construction is explicit: count each neighborhood deficit, choose one, then run bipartite matching. It need not find the nearest partition, but it is exact on the chosen partition. An O(k) gap from the rooted-star count is natural even in the exact regular template: the one matched outsider in a neighborhood fails to connect to its own shore.

## Finite omission experiment

Omit m of N physical sites uniformly, and let J₀ be the number landing in this 2k-site core. Survival conditional on J₀=j means that the omitted set is a j-clique of the complementary core. Define u₀=u₁=1 and `u_j=binom(k,j−1)/binom(2k−1,j−1)` for j≥2 (zero for j>k+1). The rooted star upper bound is U=E[u_(J₀)]. For the regular template, conditional survival agrees with u_j for j≤2; for j≥3 it is u_j(1−(j−1)/k) for j≤k+1 and zero thereafter. Indeed the only neighbor disallowed in a clique of three or more is the single matched outsider. This gives the exact finite difference between the regular example and the rooted-star bound.

For any half-regular core with survival S, the j=3 contribution alone gives
`U−S ≥ Pr(J₀=3) · [binom(k,2)−3T/(2k)] / binom(2k−1,2)`.
Consequently any sequence whose survival approaches the upper limit at positive critical intensity admits an explicit sequence of balanced regular templates at o(k²) edit distance. Equivalently, the finite deficit gives the bound
`8 binom(2k−1,2)(U−S)/Pr(J₀=3)` when the denominator is nonzero. The converse continuity estimate uses the same omission sample: D changed pair edges change survival by at most D·m(m−1)/(N(N−1)), regardless of dependencies.

The exact fixed-partition edit formula and the constructive bound were checked on all 74 labeled k-regular simple graphs on 2k vertices for k=1,2,3 by exhaustive perfect matching enumeration. This is stability of a selector overlap graph, not a statement about the distribution of actual prime gaps.
