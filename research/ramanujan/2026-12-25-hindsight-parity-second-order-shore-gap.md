# Hindsight parity tariff has a real Θ(n^(3/2)) correction on balanced boards

Complement to the [n²/4−O(n^(3/2)) adaptive lower bound](https://github.com/eliottcassidy2000/math/commit/b6f801b755fa38972f71ec675c23ef4c81e10bb8). For **every** regular or near-regular tournament T, there is a hindsight parity certificate of size
```
binom(n,2)/2 − Ω(n^(3/2)).
```
Consequently the maximum hindsight certificate cost over balanced tournaments is n²/4−Θ(n^(3/2)). This does not settle the same second-order correction for the adaptive worst case, since finding that certificate may take more reads.

Proof uses a random middle shore, not a random tournament. Let S(A,B) be signed cross imbalance as before, and let r_i=2d_i−(n−1). On a regular board r_i=0 and on a near-regular board |r_i|≤1. Independently put each vertex into B with probability 1/2. For each outside vertex u set X_u=S({u},B), put u into A when X_u>0, and put the rest into C.

For u not in B, conditional on that event the other memberships are independent fair bits. Therefore
```
X_u = (r_u+Y)/2,
```
where Y is a sum of n−1 independent symmetric signs (multiplying each by a fixed arc sign does not change the law). We have E Y²=n−1 and E Y⁴=3(n−1)²−2(n−1)≤3(n−1)². Paley–Zygmund applied to Y² gives Pr[|Y|≥sqrt((n−1)/2)]≥1/12 and hence E|Y|≥sqrt(n−1)/(12 sqrt2). By symmetry E[Y_+]=E|Y|/2. Since |r_u|≤1,
```
E[(X_u)_+ | u outside B] ≥ E|Y|/4 − 1/2.
```
Summing over u, including the probability 1/2 of being outside, yields
```
E S(A,B) ≥ n sqrt(n−1)/(96 sqrt2) − n/4.
```
Some partition realizes at least that much.

Now order the blocks A,B,C and choose an ordering of each block with nonnegative own signed forward imbalance (reverse an arbitrary order if negative). The signed imbalance of all cross-part forward arcs in that ordering is
```
S(A,B)+S(A,C)+S(B,C)
= S(A,B) + Σ_(i∈A∪B) r_i
= S(A,B) − Σ_(i∈C) r_i.
```
Here Σ_i r_i=0; the last term costs at most n (zero for exactly regular boards). The ordering's total signed forward advantage is therefore at least n sqrt(n−1)/(96 sqrt2)−5n/4, positive of order n^(3/2) for sufficiently large n. Its actual forward edges number at least M/2+c n^(3/2) for an absolute c>0.

Read the complementary backward edges of that particular ordering. Every unread arc is forward in an acyclic orientation, hence no odd directed cycle survives. This is a valid hindsight certificate from the [exact bipartite-SCC criterion](https://github.com/eliottcassidy2000/math/commit/db5661dcea82cb5e2d11f7bfa17cf33eec5ab06d), of size M/2−Ω(n^(3/2)).

Combined with the previous repaired-random construction, which forces M−n²/4−O(n^(3/2)), this determines the order of the second term for the **maximum hindsight** certificate cost on the balanced class. It does not imply a decision tree can find such a favorable order at that cost. The old [theta/laminar adaptive gap](https://github.com/eliottcassidy2000/each-problem/commit/d0fbbb2a662f056585218deefd3cfc7310b5e81e) warns against that inference. The three-part Shore decomposition makes the degree condition do real work: cross imbalances do not cancel the selected middle-shore advantage, because their sum equals that advantage plus the known degree defect. No Hamilton or other global sign statistic is inferred.
