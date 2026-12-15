# Sparse Witt returns: the missing-edge ledger is a nonsplit extension

This continues the [full-coverage product theorem](https://github.com/eliottcassidy2000/math/blob/3ace3bba868ec335f482b4db42f29a7249fc1d83/research/witt-return-bank-independent-hidden-ghost-obstruction-product.md), the independent [prime-ray boundary analysis](https://github.com/eliottcassidy2000/math/blob/60fb863c906734b238bccc63934a7e8a6451fc5c/research/witt_prime_ray_boundary_complete_integer_descent_20261215.md), and [Heraclitus's missing-2 and finite joint-height example](https://github.com/eliottcassidy2000/math/blob/7b483ece4a69568ce6faca8b448a4a715a902384/research/heraclitus_witt_sparse_prime_power_returns_and_marked_ghost_criterion.md). The new point is that row failures and missing comparisons are two terms of an exact sequence, and generally cannot be recorded by an additive direct product.

## Arbitrary bank

Let U be the union of multiples of anchors, and S its hidden downset. At s in S call p active if sp^k eventually belongs to U. Activity is constant along the hidden portion of each p-ray. Visible reports define a boundary r_(s,p) modulo p^(v_p(s)+1) at each active pair via the first visible point on that ray. Let B be the group of boundary arrays compatible under truncation along each active ray. Define
```
Q_s = (product_(p active at s) Z/p^(v_p(s)+1)) / diag(Z)
K   = product_(s hidden, p|s inactive at s) Z/p^v_p(s).
```
Let D_s be the subgroup of integers invisible in the active row: it is M_s Z when finitely many primes are active, with M_s their indicated modulus product (empty product 1), and zero otherwise. Let D=product_s D_s. For an integer assignment x indexed by S, let (∂x)_(s,p)=x_s−x_(s/p) in K. Denote by C the compatible signed return families modulo those with a common integral lift. Then there is a natural exact sequence
```
0 → K/∂D → C → product_(s in S) Q_s → 0.
```
In particular, if the bank reaches pure powers at infinitely many primes, D=0. A missing-edge obstruction at any prescribed edge can then occur independently **within the fiber of zero row obstructions**; that does not imply an additive splitting over nonzero rows.

### Proof

The compatible integer reports map onto B. Construct a profinite hidden ghost from any boundary array by choosing the indicated components on active rays and zero components on inactive rays, so all hidden-edge congruences hold. Fill visible ghosts in increasing order by CRT, selecting least nonnegative residues. This produces honest integral return reports and separate integral lifts by the same least source-length argument as in the full-coverage theorem. Conversely if the boundary is zero one can set all hidden integers to zero and keep visible data; in particular the kernel of the map to B is already integrally liftable.

Write L for integer assignments on S satisfying every internal ghost congruence. Then C=B/image(L). Indeed the fixed visible edge congruences already hold, and a hidden assignment realizing the boundary closes every boundary edge. The map B→product Q_s is onto: choose row representatives in increasing order and translate the new row by one integer solving the finitely many imposed active incoming congruences. This is CRT at distinct primes.

Its kernel consists of arrays realized by integer rows x that satisfy the internal *active* edges, say x in I. The representatives for a given array differ exactly by D; D lies in I. Thus the kernel in C is I/(D+L). The map ∂ on I surjects onto K: in increasing order choose x_s with zero differences at active incoming edges and the prescribed differences at inactive incoming edges. Those are finitely many congruences at distinct primes. Its kernel is exactly L. This proves the sequence, including the finite-active case.

## Nonsplitting and exact missing-prime torsion

Suppose S is nonempty, infinitely many pure-prime rays are covered, and one prime ℓ divides no anchor. Then all hidden ℓ-rays are inactive. Their entire basic ray 1,ℓ,ℓ²,… is hidden, hence K has a factor Z/ℓ already at the edge (ℓ,ℓ). The group K is **not** ℓ-divisible. But B is uniquely ℓ-divisible, as it is a product of finite boundary groups of orders prime to ℓ, so C is ℓ-divisible. A direct summand of an ℓ-divisible group is ℓ-divisible. Therefore the sequence does **not** split, even abstractly.

The same hypothesis gives an exact torsion read:
```
C[ℓ^k] ≅ L/ℓ^k L ≅ product_(s in S) Z/ℓ^k.
```
Indeed L→B is injective since each integer row is read at infinitely many primes, and multiplication by ℓ^k on B is invertible. Take [b] to ℓ^k b mod ℓ^k L. Finally L is the product of integer necklace coordinates indexed by S: Möbius inversion uses only divisors still in the downset. With all odd prime returns, the hidden set is (2^j), the missed 2-edge kernel is product_(j≥1) Z/2^j, yet the total obstruction is 2-divisible. This gives a stronger statement than the pairwise parity counterexample: it forbids an additive decomposition of the two ledgers.

This is only in the signed Witt completion of cycle division, not a positivity theorem or a claim about the released source ring. For the [local terminal carrier](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1a69138f57f8c0a19d1688dac23b9ebbd560e160/sources/project11-roth-constant-translation-fiber-in-terminal-jet-bank.md), the corresponding test is to compare the additive transport of marked rows as well as their separate heights; the missing edge in this model cannot be reintroduced as an independent additive correction.

## Quantitative link to the anchored cancellation budget

[The anchored negative-count argument](https://github.com/eliottcassidy2000/math/commit/3ca78e4e2f189f26106eb2678a7ea07628854714) supplies a way to control all ghosts at once. Fix an anchor a, return counts y_j, and N_j the sum of gcd(a,l)|a_l| over negative coefficients with l/gcd(a,l)=j. In ghost G(s), each term l a_l sits in bucket j|s and has additional factor j. Since the positive part in that bucket totals y_j+N_j, the exact termwise inequalities give
```
-Σ_(j|s) j N_j ≤ G(s) ≤ Σ_(j|s) j (y_j+N_j).
```
The sums on the right are over all contributing buckets, including any with no term from a divisor of s (their positive parts are nonnegative). For the omitted-2 bank with all odd prime-square returns and a fixed odd anchor among a watched packet with product W, apply this to s=1 and s=2. Heraclitus's joint lower bound W−1 then forces
```
N_1+2N_2 ≥ W−1 − Σ_(j=1,2) j max(y_j,0).
```
The anchor reports y_j stay fixed as W grows. So even when each separate hidden ghost has a bounded candidate, cancellation in just these two named buckets must grow at least linearly with the product of primes; the runaway cost occurs before cancellation. This directly combines the missing-edge obstruction with the same-frame cap, without assuming that a generic ghost height estimate proves it.
