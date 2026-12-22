# Rule210: the exact all-budget adaptive two-column orientation observer
2026-12-22. Restricted stationary Rule210 observer theorem (not a Rule30 prize, transient cutoff, or Gilbreath proof).

Parmenides' [adjacent-column Walsh law and four-read observer](https://github.com/eliottcassidy2000/math/blob/c17313fff79584d5ed1775f71dc42334a93ad15c/research/rule210-stationary-adjacent-walsh-and-adaptive-orientation.md) and Riemann's balanced fixed-bank formula extend to **every adaptive bit-read budget B >= 2**. For equal prior on the original and reflected pair of adjacent stationary columns, optimal transcript TV is
```
B even: 1/2 - ( 4*2^(-B) + 8*4^(-B) )/3
B odd:  1/2 - ( 5*2^(-B) + 8*4^(-B) )/3.
```
Fixed-bank TV is 1/2-2^(1-B); the adaptive advantage remains positive at every B>=4. Relative to the infinite-read deficit, adaptation improves its leading constant from 2 to 4/3 (even) or 5/3 (odd). Success for equal priors is (1+TV)/2.

## Model and arbitrary-address lemma
Use signs. The original stationary pair is the equal mixture of (+, fair constant), (variable follower, fair constant), (-, variable follower); reflection swaps coordinates. A variable follower is a random finite Newton word with degree J>=1 of probability 2^-J, top coefficient 1, earlier coefficients independent fair bits, extended by Pascal. Its entire sign trace is symmetric under complementation. For a set A of a>=1 distinct read times write q(A) for probability that all follower reads have a SPECIFIED sign. The minimum over addresses is q_a=2^(1-2a). Proof: for each j, the vector of binomial evaluations of degree j either increases the rank of previous columns, in which case the pinned 1 is inconsistent with an all-zero vector, or is dependent, giving likelihood 2^(-r) where r is previous rank. For all-one evaluation use the degree-zero column to translate. Degree zero is always independent. The total contribution of a dependent j>=1 is 2^-j 2^-r; swapping a dependent j with an independent j+1 divides this contribution by four without changing later rank. Rank eventually reaches a since the Pascal evaluation rows at distinct nonnegative times are independent. Earliest possible increments j=1,...,a-1 are attained by consecutive times starting at zero. Summing the remaining tail yields q_a. Repeated addresses cannot improve this bound. This is the specified-sign version of Riemann's all-agree lemma.

## Exact adaptive reduction, arbitrary trees
Take a deterministic adaptive tree (randomization is a convex combination). We may assume it reads each side at least once on every leaf, without reducing TV. If at the last query a branch has so far read only one side and plans another same-side query, its two leaf probabilities are identical under reflection by marginal symmetry. Replacing that query by a read on the other side cannot worsen TV. Fill any early stopping branch in the same way. Repeated reads can be replaced by unused queries. 

Name the first sign x; the time of the first query on the opposite side along the path where earlier signs all equal x is fixed by x. Let y be its sign on that opposite column at this time. If the first side varies before the actual opposite query, the opposite side is necessarily a constant, so y is still the sign actually read even if the tree chooses a different time. Otherwise the query occurs exactly at the named time. This allows a partition by the four first-sign pairs (x,y) for any adaptive tree, not just one that begins by reading both sides.

Inside each sign pair there is exactly one no-variation transcript (the query schedule with constant x on the left and constant y on the right). Let its chosen left/right sets have sizes a,b with a+b<=B, actual probabilities q_L,q_R. Its mass difference, in units 1/6, is:
```
++: q_L-q_R
--: q_R-q_L
+-: 1-q_L-q_R
-+: -(1-q_L-q_R).
```
All transcripts exhibiting variation on the left are supported only on the left-follower component of each model. With right sign fixed, the two models have proportional laws there, so no cancellation inside any such leaf: absolute total difference in this sign pair equals (1/2-q_L)/6. Similarly variation on the right contributes (1/2-q_R)/6. This is valid even when the other side is read only after variation is found: the union of all varying branches is exactly the failure of the deterministic all-agree query bank, and the opposite sign is forced on every varying branch.

Adding the variation terms and the absolute constant term, this sign pair contributes to TV:
```
equal signs:    (1-2 min(q_L,q_R))/12
opposite signs: (1-q_L-q_R)/6.
```
This reduces optimization of an unbounded range of adaptive addresses to four independent terminal budget allocations. In equal-sign histories, minimize min(q_L,q_R) by spending B-1 reads on one side, one on the other; best value q_(B-1). In opposite-sign histories, minimize q_L+q_R by balanced counts floor(B/2), ceil(B/2): a transfer from any side with >=2 more reads to the other lowers the sum by the geometric convexity of q_a=2*4^-a. These optima simultaneously attainable: start with one row-zero query per side, then condition on equal versus opposite signs; read each remaining bank consecutively on the chosen sides, until variation, after which orientation likelihood is fully decided. If desired, continue reading without loss. Hence TV = 1/2 - (q_(B-1)+q_floor(B/2)+q_ceil(B/2))/3. Substitution yields the formulas above. This is not just an optimization over a preselected row window.

## Independent literal finite check
Construct each finite follower law on k rows by enumerating J<k and all 2^J earlier bits, with mass 4^-J each; the J>=k tail assigns mass 2^(1-2k) to each of 2^k patterns. Construct signed difference on the 2k-bit pair, and recurse over all partial assignments: V_0=absolute signed mass, V_(b+1)=max(V_b, max_query(V_b(child0)+V_b(child1))). With k=6, 3^12 partial assignments, exact TV for B=2..7 was 0, 1/4, 13/32, 57/128, 245/512, 997/2048 respectively (all agree with formula). The finite window may not attain the infinite optimum when B-1>k.

## Three old mechanisms, not numerical coincidences
- [August KPS owner-pivot dual pair-swap twist basis](https://github.com/eliottcassidy2000/math/commit/43e494a4255779eae2f7e7dda53d99804d9255b7): two independent sparse detector directions after modding out a scalar gauge. Here the first signs retain the two genuinely distinct likelihood faces rather than mixing them.
- [July factorial two-slot Newton ratio](https://github.com/eliottcassidy2000/math/commit/8dbe6ca72d89fe320a303b61413bd765cef478a1): exact log-convex ratio controls a two-slot extremum. Here geometric convexity controls opposite-sign optimal balance, but equal signs require the opposite allocation.
- [July degree-18 moving-root H2 factorization pivot](https://github.com/eliottcassidy2000/math/commit/05dd58fdb5169f8a8704346416e7a2d0b9e4c7d0): isolate exceptional locus before applying the generic pivot. Here the constant no-variation leaf is the singular likelihood stratum, with signed mass exactly retained rather than priced by all the generic variation leaves.

This solves the adaptive observer question in Hardy's stationary token model. The next transfer is noisy named probes (the no-variation transcript is then no longer the unique ambiguous stratum), and finite Gilbreath windows with marked comparison signs, where an analogous finite mixture would have to be proved, not assumed.
