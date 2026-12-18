# The clean-erasure plateau persists across the first triple-flip threshold

Fix C≥0. For all sufficiently large t in terms of C, and t+3≤e≤2t+C, the exact worst clean parallel finishing cost is e(t+1), attained by every erased matching. This extends the [no-triple strip](https://github.com/eliottcassidy2000/math/blob/91b22b3f7f9d14341fceb166001a300210083e91/research/dark-circle-clean-erasure-plateau-uniform-to-first-triple.md) to any fixed number of rungs beyond the first triple.

Use the same high-girth degree-(t+1) regular bank with an original forest shore for all cuts of size ≤t+e. A candidate shore has size at most three for large t, since size four costs at least 4t−2. The clean erased-matching lower bound and the singleton-only upper bound from the earlier proofs still apply: in a matching each site loses one edge, and a forest shore with at least two vertices then costs at least 2(t−2)+2>t. For singleton-only ledgers the bipartition comparison of the no-triple strip applies unchanged (its only numerical assumption is 3≤e−t≤e−3).

## Charge the changed site, even in a triple ledger

If a pair is feasible it cuts at least t erased edges. If a triple is feasible it cuts at least 2t−1. Thus whenever a nonsingleton occurs there are at most 2e−t+2 erased endpoints (count the sites of one feasible pair or triple and the outside ends of its erased cuts). For large t the triple bound 2e−(2t−1)+3 also implies this inequality.

There are O_C(1) additional varying sites. A pair involving a nonendpoint must be adjacent to a site of erased degree at least t. There are at most two such sites, since three of their incident erasure sets would cover at least 3t−3>e distinct edges; each has at most one live neighbor. For a triple involving a nonendpoint, the other two sites must both be erased endpoints: one vertex has original degree only t+1, so cannot supply 2t−1 erasures alone. Each of the two endpoints must have erased degree at least t−2 since their sum is at least 2t−1. There are at most two such sites for large t, as 3(t−2)−3>e. The nonendpoint cannot be isolated in the induced triple: its live boundary alone would be t+1, and the disjoint remainder could not subtract any live boundary. It is therefore a live neighbor of one of these heavily erased sites, each of which has at most three live neighbors. In total the union U of all varying labels has size m≤2e−t+10.

Give each site v fresh read degree t+a_v+C+4, with a_v=0 for nonendpoints. For base versus singleton it suffices to use t+a_v. For a singleton u versus the pair {u,v}, use the bound from the no-triple strip: the pair has at most a_u+a_v−t residual lies and the singleton at most a_u−1, so t+a_v+2 suffices. For pair versus triple differing in one site the triple retains at most e−2t+1≤C+1 lies, so t+C+2 suffices. These exhaust one-site differences. For a difference of h=2,…,6 sites, at least h(t+C+4)−h(h−1)>2t queries differ for large t. The required Hamming distances thus all hold.

## The degree budget fits

Bipartition the forest induced by U. Inside each part of size p, use a fresh circulant-style bank of degree min(t+C+4,p−1), with at most one parity incidence short, as in the no-triple strip. Then fill the remaining per-site demands with fresh outside comparisons. The two part deficits cost at most (t+C+5)²/4+1 extra reads beyond half the baseline degree sum; the erased-degree demand costs another 2e. Therefore the total is at most
```
(2e−t+10)(t+C+4)/2 + (t+C+5)²/4 + 1 + 2e
= e(t+1) − t²/4 + O_C(t).
```
It is strictly below the cost of an erased matching when t is large enough. This proof permits multiple triple candidates without enumerating their overlaps; bounded residual lies and a bounded number of nonendpoint labels do the work. It does not prove uniformity for e−2t increasing with t, or handle lies in surviving bank reports.
