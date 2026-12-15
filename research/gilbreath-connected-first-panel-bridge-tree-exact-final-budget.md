# Bridges in a two-batch comparison audit

Use a connected first comparison graph, one lie total, and any final vertex-pair comparisons (repeats permitted). Write B for the number of bridges. For B≥1, a *valid* first transcript requires at least **ceil((B+3)/2)** final comparisons, regardless of the bridge-tree shape. A path of B bridges attains this. For B=0, a valid transcript needs no repair.

## Path-signature lower bound

A valid transcript has a baseline tape. Its other candidates are obtained by flipping the cut at one bridge; a candidate of this kind has spent the lie. The baseline has not. Contract the bridgeless components to a tree. A final comparison tests exactly the bridge alternatives on the path between its two components. Thus the bridge signatures must all be distinct and have weight at least two: a word of weight at most one could come from the baseline with at most one final lie.

Each leaf of the bridge tree must receive at least two path endpoints, since its sole edge needs weight two. Each degree-two vertex needs at least one path endpoint, since otherwise its two incident edges have identical signatures. Let n_j count degree-j vertices and n_{≥3} count branching vertices. There are at least 2n₁+n₂ endpoints, which is at least B+3 since n₁−n_{≥3}≥2 and n₁+n₂+n_{≥3}=B+1. A comparison has two endpoints, proving the lower bound.

For k comparisons on a path, use the sequence of nonzero signature supports
    {1,2}, {1,2,3}, {2,3}, {2,3,4}, {3,4}, ..., {k−1,k}.
It has 2k−3 distinct words, each of weight at least two. Each symbol is active over one interval of edges and hence is one path query. Truncate to B words. This attains the bound.

## Combining the valid branch with the spent-lie branch

Suppose the initial graph has N+s edges, s≥1. Remove its B bridges. On its nontrivial components, the cycle ranks add to s+1. A component of rank 1 contributes one series class; a component of rank c≥2 has at most 3(c−1) degree-two chains, as in the [cubic core calculation](https://github.com/eliottcassidy2000/math/blob/f80347f13561a16545229a340b6affbc2e3c4f61/research/gilbreath-unrestricted-two-batch-bridgeless-panel-optimal-series-core.md). Hence there are at most 3s classes altogether: if there are q≥2 nontrivial components, their bound is 3(s+1−q)+q≤3s; if q=1 its rank is s+1≥2. Some class therefore has size at least L=ceil((N+s−B)/(3s)). On an invalid transcript all candidates have spent the lie; their toggled edges form exactly one series class by the [cut syndrome criterion](https://github.com/eliottcassidy2000/math/blob/c78c32edb016fa79bc4e4805bccc2a8f3eea0e74/research/gilbreath-first-panel-series-class-exact-one-lie-branches.md). A class of size L≥2 takes ceil(L/2) unrestricted final reads; a singleton takes zero.

Balance a cubic core on N−B vertices and attach a bridge path of length B to one vertex. This attains both branch bounds simultaneously when N−B≥2s and, for a simple s=1 core, N−B≥4. Thus in this range the optimal total for the specified N,s,B is N+s plus the larger of the two final charges. In particular bridges can improve finite totals: at N=12 a one-edge tail on the 11-site balanced theta takes 13 first reads plus 2 final reads, total **15**, versus **16** for the best connected bridgeless first panel. At 512 sites the connected panels' optimum remains 531: the same lower bounds rule out a smaller budget even allowing bridges, and the cubic panel attains it.

The weight-two requirement is specific to a valid transcript and its unspent lie. Treating this as ordinary spent-lie interval search would underprice bridges. This is an unrestricted comparison benchmark, not a dyadic construction.
