# Independent Collatz swap cubes: exact halving and primitive-start budgets

This extends [Littlewood's 63 diamond and dyadic triple](https://github.com/eliottcassidy2000/numerology/blob/8c61c155b05af6bea6441a066313448608e4f1ec/63/collatz-swap-diamond-and-dyadic-pythagorean-odd-leg.md) to arbitrarily many disjoint adjacent slots. A **swap cube** chooses independently whether to exchange each of r disjoint adjacent unequal pairs in one fixed positive halving word. It is a **join cube** if its 2^r words can send positive odd starts to the same odd target. A primitive join cube additionally requires that no start be divisible by 3 (intermediate sites already satisfy this). It does not imply a cycle or descent certificate for an arbitrary starting point.

**Exact minima in this class.** The least total halving count is
```
ordinary:   2r + 3(9^r−1)/4
primitive:  2r + (33·9^(r−1)−9)/4       (r≥1).
```
At r=1 both cost 8, the archived (1,7) row. At r=2 four starts can merge in four odd steps for a total of 64 halvings; asking that all four admit odd integer predecessors raises the minimum to 76. The first bank has pairs (1,7),(1,55), the second (1,19),(1,55). The two results concern disjoint adjacent switches, not the minimum over arbitrary four-word families.

## Endpoint and prefix test

For a word of length k with total H, the terminal is (3^k x+C)/2^H, where C=Σ_(i=0)^(k−1) 3^(k−1−i)2^(a₁+⋯+a_i). For fixed k,H the condition on an odd target y is 2^H y≡C mod 3^k. This is sufficient for all sufficiently large odd y in that class: induct by peeling the final exponent, using C=3C_prev+2^(H−a_k) to recover a positive odd predecessor and the previous congruence.

Exchanging a,b after j prefix steps of total U changes C by
```
Δ = 3^(k−j−2)·2^U·(2^b−2^a)
```
(up to orientation). The same Δ applies independently of other switches because each full pair preserves its sum. Thus a join cube is possible iff each Δ is divisible by 3^k. Equivalently a,b have even difference 2d and 3^(j+1) divides d, since v₃(4^d−1)=1+v₃(d). Sorting the r pairs by position gives j≥0,2,…,2r−2. Attaining these positions, taking smaller exponent 1 and d=3^(j+1) in each gives the ordinary minimum.

## One additional ternary digit, only when needed

For each switch, divide Δ by 3^k before looking at the starts modulo 3. Call it active when this quotient is nonzero mod 3 (equivalently v₃(d)=j+1). Changing the odd terminal within its joint progression moves all initial residues by a common translation through F₃. Two active binary choices already cover all three residues by subset addition, no matter the signs. Zero or one active choice leaves a residue unused, and a common translation moves zero to that unused class. Thus with all starts primitive **at most one switch is allowed to pay just the ordinary price**. All others must have d divisible by 3^(j+2). Leave the *last* pair active to maximize the saving; all earlier positions cannot beat the minimal positions. Summing gives the displayed primitive minimum.

For any given join bank with t active switches, the best odd terminal in its common progression retains exactly
```
2^r − 2^(r−t) floor(2^t/3)
```
primitive starts. Negating an active increment amounts to complementing its binary choice plus a common translation. So its count reduces to sums of t bits mod 3. Their three multiplicities differ by at most one: start from (1,0,0) and each update maps a triple to successive pair sums, which preserves the maximum-minus-minimum. This is the cyclic three-vertex register, not a claim about a tournament path count.

## Genuine merge tree, not only modular agreement

Take a sufficiently large common target y. At a boundary after a whole swap pair, histories coincide exactly when their remaining suffix words coincide. Indeed distinct suffixes of the same length and total have different C: subtract the initial 3^(k−1) term, then the least nonzero dyadic valuation in the remainder reads the first prefix exponent, and repeat. Thus different suffixes give different starts at the boundary. Within a pair, opposite choices have different remaining halving totals at the middle site, hence their affine functions of y have different slopes, and can coincide for at most one y. Different time levels also have different slope (their remaining odd-step counts differ). Excluding finitely many targets makes the resulting binary merge tree exact.

For the optimal two-switch ordinary example, the terminal odd residue contains y=161, and the sorted merge levels have 4→2→1 sites. For the optimal primitive example, y=485 gives starts 452414369223067245099235, 452414369223067245040981, 451947962656857897449699, and 451947962656857897391445. All are nonzero mod 3; the explicit words are the independent choices of (1,19)/(19,1) and (1,55)/(55,1).

Related archives: the [odd-square triangle fibre](../05-knowledge/results/odd_square_20260921_triangles.md) keeps both roots of the 63 triple; the [reflection sidecar](https://github.com/eliottcassidy2000/abstract-structures/blob/82d4b374c0b51cec5320afb7b6bba550c5b664a7/abstract-concepts/odd-reflection-signed-edges-nested-node-shells-and-gram-bits.md) distinguishes having a quotient from reading the first lost bit (here a ternary digit); the [first-exit packet](https://github.com/eliottcassidy2000/abstract-structures/blob/63598006ba0f79bcd7d6895957dc67a7d4d450e9/abstract-concepts/collatz-first-exit-packets-reciprocal-charging.md) is a separate example where a real marked merge boundary, not a coarse width, controls what can be combined.
