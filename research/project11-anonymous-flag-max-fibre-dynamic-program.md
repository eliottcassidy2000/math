# How large can a single anonymous projective timetable be?

[Euler's exact census product](https://github.com/eliottcassidy2000/math/blob/13f9e09793abdb2a4b77f6f45cc075140ea6a52e/research/euler-project11-projective-flag-collisions-count.md) gives a factorial lower example. At slope one the worst ambiguity is much larger: for n=r−1 marked coordinates, the largest fibre is n! exp(−Θ(n)), not merely about (n/2)!. The exact maximum, with a maximizing timetable, is available by a one-state dynamic program with O(n³) transitions. More generally the n! exp(−Θ_e(n)) conclusion holds for every fixed slope e.

## Exact maximization at slope one

Index deadlines u=0,…,n−1 and let m_u be their multiplicities. Scan upwards and before deadline u let q=Σ_(v<u)m_v−u. Feasibility is exactly the requirement that the queue q starts and ends at zero and is never negative: at least u coordinates have to receive deadlines below u. Choosing m at the current step changes q to q+m−1. The multiplicity denominator in Euler's formula can be absorbed **locally**, so the contribution is
```
binom(q+m,m).
```
Indeed if S earlier occurrences were placed and we temporarily order all equal deadlines, their factors in the ascending placement-count product are (S+1−u),…,(S+m−u). Divide by m!. Therefore initialize D_0(0)=1 and update
```
D_(u+1)(q+m−1) ← max{D_(u+1)(q+m−1), D_u(q) binom(q+m,m)}
```
for m≥0, q+m≥1 and Σ_{v≤u}m_v≤n. Read D_n(0); backtracking recovers the actual multiplicities. The counts have at most log₂(n!) bits, so this is also polynomial bit complexity. The first twelve values starting at n=1 are
```
1, 1, 2, 4, 9, 27, 96, 384, 1536, 7500, 37500, 194400.
```

For clarity, the ascending factors are the same as Euler's descending factors: at sorted position i (one-based), deadline u allows n−u coordinates, and n−i higher occurrences have already taken eligible coordinates. The available count is i−u. This is also why the queue criterion exactly captures feasibility.

## Lower and upper growth at any fixed slope

For n=2m, double each deadline 0,…,m−1 and use no others. At slope one the rising half of the queue has q=u and m_u=2. Its product is
```
∏_(u=0)^(m−1) binom(u+2,2) = m!(m+1)! / 2^m .
```
The remaining zero choices have weight one. This construction works at every integer slope e≥1 since all coordinate caps only increase. Append a uniquely largest deadline e(n−1) on an extra last coordinate for odd n. In particular this gives n! exp(−O(n)) and asymptotically twice the n log n leading information loss of the earlier half-permutation example.

For the upper bound at slope e, take n≥4e, put t=floor(n/(2e)) and call deadlines ≥et high. They must avoid the first t coordinates. If at least n/4 occurrences are high, among uniformly random permutations of individually labeled occurrences the legal fraction is at most (1−t/n)^(n/4)≤exp(−t/4); identifying equal values only reduces the number of legal flags. Otherwise over 3n/4 occurrences use at most et≤n/2 distinct low values. There are then at least n/4 repeats and the denominator ∏ m_u! is at least 2^(n/4). Both cases bound a fibre by n! exp(−Ω(n/e)). Since n! is the complete named flag count at slope one, the worst anonymous timetable loses all but O(n) bits of its logarithmic scale, while still losing a positive linear number of bits less than complete erasure.

These are exact counts on realizable ordinary companion flags. No claim about a geometric or Witt model follows.
