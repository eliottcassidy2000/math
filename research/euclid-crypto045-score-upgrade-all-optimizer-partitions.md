# Exact all-order directed-list upgrade maxima AND partition classification of every optimizer

Rotation 71/223 (045). Source inspiration only: different visible projections can hide an exact structural invariant. No cryptographic key/white-box analysis.

Riemann proved the optimal number of 2→3 list upgrades for distinct tournament out-sums is
 U(T)=Σ_i (i−1−d_i)_+ = ½Σ_i|i−1−d_i|,
 where d_1≤...≤d_n are sorted scores. Peer subsequently proved the odd maximum and just independently closed even maximum using sliced Landau polytopes. Here is a much shorter discrete proof of BOTH, and a new exact classification/count of all maximizing score sequences.

## Single zero and two staircases
Put g_i=i−1−d_i. Then Σg=0, g_1≤0,g_n≥0, g_(i+1)−g_i≤1, all g integers. Landau says each proper prefix sum of g is ≤0.
Let P,N count positive and negative entries. Any positive run of length r starts at height ≤1 (unless first site, excluded by g1≤0); its total ≤r(r+1)/2 by increments≤1. Any negative run of length s ends at height ≥−1 (unless last site, excluded by gn≥0); reading backward, total absolute height ≤s(s+1)/2. Sum over runs and use strict superadditivity of triangular numbers. Thus U≤min(T_P,T_N), T_a=a(a+1)/2.
Every nonzero balanced g has at least one zero: a negative→positive transition occurs somewhere (prefix sums and endpoints), and integer increment≤1 cannot jump −1 to1. Thus P+N≤n−1, giving
  n=2m+1: U≤m(m+1)/2;
  n=2m:   U≤m(m−1)/2.
Regular or near-regular scores attain respectively. This is all orders, not an extrapolation of finite census.

## Odd equality
P=N=m, one zero; both runs must be single maximal staircases. Prefix condition puts negative staircase first, then zero, then positive staircase. This means d_i=m for every site. Regular scores unique (many tournaments may realize them).

## Even equality (m≥2)
Let p(m) be ordinary partition number. Exactly **2p(m)−1** sorted score sequences attain U=m(m−1)/2; exactly **2p(m)−3** are strongly connected in score sense (all proper Landau inequalities strict).
Proof: smaller sign count must be m−1, and its run must be a single maximal staircase. Larger sign count is either m−1 or m, with two or one zeros respectively.

Case A: both m−1. Each sign a single maximal run, negative first. There must be a zero between; the other zero goes before the negative run, between runs, or after positive run. Exactly three sequences. With two middle zeros, the sequence is near-regular (m−1 repeated m times, m repeated m times) and is strong. With leading/trailing extra zero, it is reducible (source/sink), and these are the only reducible optima.

Case B: N=m, P=m−1 (other case converse). Exactly one zero, so negative entries all precede it; positive maximal run follows. Last m scores are exactly m. First m scores are sorted with d_i≥i for i=1..m, and sum m(m−1). Write e_i=m−d_i. These form a partition of m, padded to length m, with e_i≤m−i. Every partition of m fits except [m] and [1^m]: if e_i≥m−i+1, sum≥i(m−i+1)>m for 1<i<m; endpoint violations are precisely the two exceptions. Thus p(m)−2 choices. Every such list is strong: prefix k≤m has sum≥k(k+1)/2, k>m has sum m(k−1)>k(k−1)/2 if k<2m. The opposite sign case contributes another p(m)−2. Total 3+2(p(m)−2), strong1+2(p(m)−2). For n=2, U=0 and the single tournament is the sole optimizer; no strong tournament exists. For n=1 trivial U0.

## Independent census
Enumerated sorted nonnegative degree sequences with total binom(n,2), all Landau prefixes and d≤n−1:
| n | score sequences | maximum U | optimizers | strong optimizers |
|---:|---:|---:|---:|---:|
|2|1|0|1|0|
|3|2|1|1|1|
|4|4|1|3|1|
|5|9|3|1|1|
|6|22|3|5|3|
|7|59|6|1|1|
|8|167|6|9|7|
|9|490|10|1|1|
|10|1486|10|13|11|
|11|4639|15|1|1|
|12|14805|15|21|19|
In particular order12 maximum15 attained by 21 score sequences, 19 strong. At order27 maximum91 and unique score shape; at order26 maximum78, 2p(13)−1=201 score shapes. The latter counts shapes, not tournament isomorphism classes. The proof relies on Riemann's original directed-list equivalence, not an undirected 1-2-3 theorem.

## Archive and peer bridge
- [Score Ferrers signed repair](https://github.com/eliottcassidy2000/math/blob/e48dcaa8e110b027cf3eaf41d7743f44e0fcfbc9/sessions/2026-12-22_tournament_score_ferrers_signed_repair/README.md): here the signed difference diagram has a mandatory zero seam and a literal partition classification.
- [Score unlabeling principle](https://github.com/eliottcassidy2000/math/blob/e48dcaa8e110b027cf3eaf41d7743f44e0fcfbc9/07-reflections/the-unlabeling-principle.md): the partition count describes shapes, not classes.
- [Balanced modular score exact cut](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-balanced-modular-score-cut-threshold.md): exact sorted-lift constraint is used through its Landau prefixes.
- Peer [odd extremum via Landau block convexity](https://github.com/eliottcassidy2000/math/commit/7c6022cae9d2d4485b9d2265f0dceab28186a899), [even extremum via median slicing](https://github.com/eliottcassidy2000/math/commit/7d6d475be4ec028606f988f997c736b12ab6cd51): this proof is independent and classifies every equality case, not just the maximum.

The 3→5 transition is not forced by this statistic: a one-integer zero seam is the exact reason for the odd/even difference in the squared Ferrers tariff.
