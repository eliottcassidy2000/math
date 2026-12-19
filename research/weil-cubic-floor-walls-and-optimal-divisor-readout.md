# The cube staircase and a sharp divisor readout from product carries

**Status:** proved. The three scalar formulas are inherited; the labeled quotient and optimal fixed-column readout are the extension.

## 1. Two staircases, one wall; a third board reads its divisor coordinates

Write the three sums as C(n) (cube), P(n) (product), and R(n) (cube-root). Put M=(n−1)(n−2). In the rectangle 1≤i≤n−1, 1≤j≤M, the inequalities nj≤i³ and i³≤nj cover it and overlap precisely at equality. Their cell counts are C(n) and R(n); the bounds follow from (n−1)³=nM+(n−1) and nM<(n−1)³. The equality cells are (i,i³/n) for n|i³. The involution i↦n−i pairs the cube remainders to n except at zero. Pairing product entries i and n−i does the same in each column. Consequently the corrections to the proposed polynomial baselines are Z₃/2, Z₂/2, Z₃/2, respectively, where Z₃=#(0<i<n:n|i³) and Z₂=#(0<i,j<n:n|ij). Thus C and R have their displayed values for every squarefree n, and P precisely for primes (n≥2). For instance n=6 satisfies both cubic formulas but not the product formula. See the [September reciprocity note](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/05-knowledge/results/arithmetic_braids2_20260917_floor_reciprocity.md) and its [odd-function companion](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/05-knowledge/results/collatz_mod6_20260917_floor_sums_odd_functions.md).

Instead of adding the product terms, keep the antipodal carry at each address:
```
B(i,j) = floor(ij/n) + floor((n−i)j/n) − j + 1 = [n divides ij].
```
The support of row i is exactly the nonzero multiples below n of n/gcd(i,n). Equal-support rows are precisely equal gcd layers. Discard the empty unit row class and order the rest by inclusion. This recovers the poset of proper nontrivial divisors: support(d)⊆support(e) iff d|e (to prove necessity test column n/d). In the quotient on both axes, complement d↦n/d is the least neighboring class. After formally adjoining bottom and top, the prime classes are the atoms, and the squarefree proper classes are the joins of sets of atoms. Therefore the three counts F,U,S of the [divisor ledger](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/05-knowledge/results/trijection_reset_20261020/arithmetic.md) are obtained from the board without naming any prime. This is an object-level connection; it uses the local carries, not a claim that the three scalar sums already encode the same marked objects.

## 2. Sharp named-column budget

Let n=∏ℓ^a. Choose column n/ℓ^t for each prime ℓ and each 1≤t≤a. Its bit is [v_ℓ(i)≥t]. These are unary valuation coordinates. The bank recovers the divisor order by bitwise inclusion.

**Exact lower bound for order recovery.** For every (ℓ,t), to witness non-inclusion take x=ℓ^t and y=n/ℓ^(a−t+1). These have x≰y but y meets every coordinate threshold except at ℓ above t−1. A column with bit one on x and zero on y must therefore have threshold vector exactly the single coordinate (ℓ,t). Both labels are proper nontrivial when the support has at least two primes, including n=pq. Hence the fixed **order-recovery** budget is exactly Ω(n) for every n with at least two prime factors. This is the claim used below; injectivity alone is a different problem.

For n=ℓ^a, proper labels have exponents 1,…,a−1; the necessary and sufficient thresholds are 2,…,a−1. Prime n has no proper classes. The inherited balanced families therefore have sharp order budgets 0, 1, 4 for p, p³, p²qr. In p²qr, four are also necessary for mere identification: ten classes cannot fit in three bits.

## 3. Keep both the tags and the wall

For n=p²qr write the four bits in order p,p²,q,r. The three prime tags from the [two-shore matching chart](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/research/fus-two-shore-matching-nine-clock-joint-law.md) become literal word edits:
```
p: 1000 -> 1100 :p²
q: 0010 -> 1110 :p²q
r: 0001 -> 1101 :p²r
```
This realizes the old map ℓ↦p·lcm(p,ℓ), retaining the distinct p tag and the exchange of q and r. Meanwhile the cubic staircase marks only pqr among the divisor classes: its wall predicate is first bit AND third bit AND fourth bit (1011). Thus p² is a nonsquarefree copy but **not** on the wall, while pqr is on the wall but **squarefree**. For n=p³, both proper classes are on the cube wall, but the square wall marks only p² and recovers the unique necessary bit. For prime n neither wall has a nonzero point. In particular the cubic-wall layer may be completely blind to the distinction the matched divisor shores retain. The repaired decomposition is a tagged copy, not the assertion that primes and squarefree divisors are disjoint.

Independent exact replay: all three corrected polynomial identities and the valuation-bank order for n=2,…,220, including 3,525,170 antipodal product carry checks. No conclusion about Fermat primality or Pollock representations is used.
