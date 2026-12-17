# From narcissistic digit carries to marked twin-prime tests

The [base-count atlas](https://github.com/eliottcassidy2000/numerology/blob/33e25caa850627f4ff0bc6055d54a7b94ceecc45/atlases/narcissistic-base-counts-carry-and-twin-deficit.md) checks the 2–16 census, including the 202/203 zero convention in base 15, and proves a carry obstruction: no two multidigit Armstrong fixed points in the same base are two apart. This note transfers the **marked carry**, not the fixed-point count, to the Hardy–Littlewood triangle-deficit project. It gives exact local coefficients, a sufficient open family of weighted prime estimates, and a limitation of finitely many such readings.

## The prime carry has an explicit local law

Fix (b\ge2) and a twin start (p>b), meaning p and p+2 are both prime. The final digit (b-2) is forbidden because then (p+2) is divisible by (b). Thus adding 2 carries across at least (j\ge1) positions exactly when (p+1\equiv0\pmod{b^j}). Write (K_b(p)=\max\{j:b^j\mid p+1\}), including zero.

Let (s_2=2C_2) and (
u(2)=1,
u(\ell)=2) at odd primes. For any positive (m) put
```
ρ(m)=m∏_{ℓ|m}(1−ν(ℓ)/ℓ).
```
These are exactly the admissible classes for twin starts modulo m. The carry class at depth j is the single admissible class −1 modulo (b^j). Equivalently in the variable t the two forms are (b^jt-1,b^jt+1). At primes not dividing (b), multiplying by (b^j) is invertible, so the local factor is unchanged; at primes dividing (b) neither form vanishes. The Hardy–Littlewood prediction for this class is ((s_2/\rho(b^j))X/\log²X), and (ho(b^j)=b^{j-1}\rho(b)). In the predicted distribution, the nonzero depths therefore have a geometric tail. Its generating function is
```
P_b(z)=1−1/ρ(b) + ((1−1/b)/ρ(b)) z/(1−z/b).
```
For example in base 10 one third of twin starts are predicted to carry, and each further depth costs another factor of ten. In base 6 all sufficiently large twin starts necessarily carry once. For two arbitrary bases with powers m and n, the joint carry is exactly the single class −1 modulo lcm(m,n), so the local joint fraction is (1/\rho(\operatorname{lcm}(m,n))). It factors for coprime m and n; it does not generally factor when the radices share a prime.

## Which marked prime estimates would suffice?

Define the actual normalized read
```
F_X(z) = (log²X/(s₂ X)) ∑_{p≤X, p,p+2 prime} z^{K_b(p)}.
```
If (F_X(z_i)\to P_b(z_i)) on any infinite fixed set of real (0<z_i<1) with an accumulation point inside that interval, then (F_X(1)\to1): this proves the twin main term and hence the [triangle-deficit bound](https://github.com/eliottcassidy2000/math/blob/ae43bc09941bdcb596ab648163116eb65a832b4e/research/hardy-littlewood-triangle-deficit-isolated-gap-and-two-log-scales.md). The implication also gives the predicted carry distribution. The ordinary twin asymptotic alone is not asserted to imply the carry-distribution predictions.

Proof: the ordinary twin upper bound bounds the normalized mass uniformly. For each fixed j, the [Selberg upper-bound sieve](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/on-the-hardylittlewoodchowla-conjecture-on-average/C19085D31D180641DCE8C6208B5061DA) on the two forms (b^jt\pm1) gives normalized limsup of the tail (K_b(p)\ge j) at most (C_b b^{-j}), with constant independent of j in this limsup statement. In fact the residues at all primes outside b are the two distinct or coincident roots as above, independent of the exponent j; the local constants are fixed and (\log(X/b^j)\sim\log X) for fixed j. One can apply the sieve directly to the linear forms: the count of each forbidden residue class mod d in the t interval is its interval length divided by d plus (O(1)), and the primes at or below the sieve cutoff contribute only up to twice the cutoff. Thus limiting mass cannot escape to larger carry depths.

Extract a convergent subsequence of the normalized mass at every finite depth. The functions of z converge uniformly on compact subdiscs (|z|<1), either by the bounded-total-mass geometric remainder or by the sharper depth bound. Any limit is analytic there and agrees with (P_b) on the accumulating set, hence is (P_b) everywhere on the disc. Its coefficients are therefore the unique possible limits, and tightness gives the convergence of their sums at one. No unproved carry estimate is being used to justify tightness.

A **finite** list of fixed probes away from one does not determine the total in the abstract depth-count model, even with nonnegative masses and an exponential tail. Add a sufficiently small signed polynomial multiple of (prod_i(z-z_i)) to (P_b); when depth zero is forced absent also multiply the polynomial by z. Only finitely many strictly positive coefficients (apart from any excluded zero slot) are modified, so they can remain nonnegative. The probes are unchanged but the value at one changes. This is a model obstruction, not a claim that actual twin primes can realize the altered depths.

The [shared-Goldbach three-prime](https://github.com/eliottcassidy2000/math/blob/dd4b73c8aaf385cd61943df7d343676d27ba0118/research/hardy-littlewood-twin-deficit-shared-goldbach-summand-one-residue.md) and [near-diagonal tent](https://github.com/eliottcassidy2000/math/blob/82340f64b14cb9336c8a40cee1630eb2cfbb56ec/research/hardy-littlewood-near-diagonal-three-prime-tent-calibration.md) counts can keep these marks on the twin factor. The missing step is a weighted prime estimate on the actual paired positions. The census's total, and even all exact digit-power identities, do not provide it.
