# Two marked readouts: minimum-support Fibonacci weights and the mixed Paley projector

## 1. The seven-support threshold really is 144 units

Build on the [sharp projective repair threshold](https://github.com/eliottcassidy2000/math/blob/44d99eb715463d28a3e9071929a0ffa7e2265248/research/first-25-farey-repair-sharp-digit-threshold-1440.md). Give distinct marked directions positive integer weights. The score of a root-to-depth-d path is the sum of the prefix occupancies; an extra digit matters if its minimum strictly exceeds that at depth d−1. Use q root branches and p children at every later node, p,q≥2. Work at the minimum possible support q+(p−1)(d−1).

At d=1, q unit weights are optimal (old minimum zero). For d≥2, some old minimizing branch must itself increase at its next internal cut. All other branches have at least one mark; the sharp support bound therefore forces exactly one recursive branch at its own minimum support and one mark in every sibling. A singleton has unchanged branch minimum equal to its weight: follow it into the branch and diverge at the first internal cut. Thus every sibling must weigh strictly more than the recursive branch's old score including that branch's root.

For the homogeneous p-tree let T_r and C_r denote the simultaneous minimum total weight and old optimal score on minimum-support r-digit forcing boards. Then T_1=p, C_1=0. With A=T_(r−1)+C_(r−1), necessarily
```
T_r ≥ T_(r−1)+(p−1)(A+1),   C_r ≥ A .
```
Both bounds are attained together by assigning every sibling weight A+1 and using the recursively optimal board. Induction also shows that this construction increases the score by exactly one and minimizes the largest individual weight: at r≥2 a singleton forces that maximum to be at least A+1, and the recursive maximum is at most T_(r−1)≤A+1. The same final step works with q in place of p at the root, and equality forces these weights recursively up to the placement of the comb.

At p=2, with F_1=F_2=1, T_r=F_(2r+1) and C_r=F_(2r)−1 by the Fibonacci recurrence. At the projective root q=3 and d≥2 the minimum weight is F_(2d+2), and the largest individual weight must be at least F_(2d). In particular the fifth binary digit with seven rays needs weights
```
55,55,21,8,3,1,1  (sum 144; score 54 → 55).
```
No smaller total weight, or a cap of 54 on each weight, can make this seven-ray board sensitive to the fifth digit. This does not contradict the 48-unit theorem on unrestricted support. In the same fixed seven-ray support model the binary part of 144→1440 therefore has a genuine transition at 144 *weight units*. The [archived 144/1440 Collatz diagnostic](https://github.com/eliottcassidy2000/abstract-structures/blob/a9530ba4e4d838adc1f0940457f3944f2600c8f0/concepts/local-update-global-read/collatz-priced-reset-144-and-1440.md) uses those numbers as residue moduli, not as occupancy budgets.

## 2. The mixed tournament block observer has a ramified denominator

Use the [mixed two-prime tournament formula](https://github.com/eliottcassidy2000/math/blob/0c40a710e2467affc7b2cec094c227e6b497cd7c/research/mixed-paley-two-prime-tournament-clocks-four-types.md). For distinct primes p,q≡3 mod 4 with p the inner block size, write S_A=A−Aᵀ, S_B=B−Bᵀ. The skew adjacency is
```
S = S_A⊗I + (2I−J)⊗S_B.
```
For a Paley matrix of order m, the skew matrix annihilates constants and squares to J−mI (equivalently use the two common-neighbor counts or the quadratic-character correlation). Thus H=−S² is diagonalizable over the reals. On block-constant vectors its eigenvalues are 0 and L=(p−2)²q. On the complementary subspace its eigenvalues are p and p+4q±4sqrt(pq): decompose the second factor into its constants and its orthogonal complement, and use the commuting factors with imaginary eigenvalues ±i sqrt(p), ±i sqrt(q). None of these three fine eigenvalues equals 0 or L: p≠L by distinct primes, and sqrt(pq) is irrational. Set g(X)=(X−p)[(X−p−4q)²−16pq]. An exact projector onto the full block-constant subspace is
```
E = (I−H/L) g(H)/g(0) + (H/L) g(H)/g(L) = (J_p/p)⊗I_q.
```
This recovers the blocks without first naming any pair or assuming p≥7. In particular the size-21 orientation with inner size three still has a rational polynomial decoder even where the dominant eigenvalue does not identify its blocks.

The factor p in the final matrix is intrinsic. Over any field of characteristic p there is **no** equivariant linear retraction onto the block-constant subspace. The simultaneous inner translation of order p fixes that subspace pointwise. Any equivariant linear map into it therefore takes the same value on every basis vector in a given block, and takes their sum to p times that value, i.e. zero. A retraction must instead fix that sum. Over characteristics different from p the averaging matrix is the equivariant retraction (regardless of whether the spectral polynomial can be reduced as written). This is a marked local obstruction of the same type as averaging a refinement by an odd-order group in binary arithmetic: the relevant condition is invertibility of the orbit size. It is not an obstruction to nonlinear block recovery, Chan–Pak path-count transfer, or the existence of an absolute shtuka.
