# CRT height as a positive square-coin test, and why greedy gluing can fail

**Status: proved.** These are exact comparison laws for integral square roots of −1, not an absolute shtuka construction or a bound for unrelated global heights. They extend [the CRT branch-score notes](https://github.com/eliottcassidy2000/math/commit/e640554f7f3fea97c847f8dab3d0a2ae0d78f292) and [Euler's size obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797043140299639).

## 1. Strict improvement iff a two-coin equation has a positive solution

Let M>1 be odd squarefree and admit square roots of −1. Represent each root modulo M² by its unique even integer in (−M²,M²), and identify opposite signs. Let U be the positive representative of one branch. For each unordered proper coprime split M=AB, orient the other root v so that it agrees with U modulo B² and with −U modulo A². There is exactly one such signed root in (−M²,M²) by CRT with the even parity condition.

**Claim.** This branch improves U iff
```
U = a A² + b B²       with integers a,b >= 1.
```
When it improves, its oriented root is v=a A²−b B², and its saving U−|v| is 2 min(a A²,b B²).

Indeed, 2A² divides U+v and 2B² divides U−v, and both are strictly positive exactly when |v|<U. Conversely, a positive solution gives exactly those congruences and |v|<U; v cannot be zero because it is a root of −1. There is at most one positive solution because any two differ by a multiple of (B²,−A²), whereas U<M². In particular, let a₀ be the least positive residue of U(A²)⁻¹ mod B². An improvement exists exactly when a₀A²+B²≤U. This is one modular inverse with no search over lift sizes. It sharpens the two separate factor-size constraints to a joint cutoff A²+B²≤U and an exact residue test within it.

For M=3796²+1=157·91781 and U=27349456862, the two coefficients are 426060 and 2; the mixed root is 6345550982. The saving comes from keeping both signed components in the same integer frame.

## 2. The fixed-height repair graph and an exact greedy failure

Suppose all retained even representatives have absolute value ≤H, with H<M². For distinct branches, the alignment above gives
```
2 A² <= |u+v| ,   2 B² <= |u−v| .
```
Thus max(A,B)²≤H. So any move flipping at most k coordinates (up to simultaneous global sign) is impossible anywhere below H if the product of the k largest prime factors is <M/sqrt(H). More generally, any subset of coordinates with product ≥sqrt(H) determines a retained branch *up to global signs*: agreement on them after an overall sign would force |u−v|≥2H, impossible for distinct branches. These are finite-height obstructions, not merely cardinality bounds on the full residue cube.

An exact trap appears at M=512²+1=262145=5·13·37·109. Use the direct root U=67109632 as mask 0, freeze 109, and use bits 1,2,4 to flip 5,13,37. The fourth single-prime move is therefore XOR 7. Absolute balanced roots by mask are
```
0       67109632
1    10928090532
2    30023305018
3    41018505182
4    28478738982
5    17483538818
6     1611675668
7    12606875832
```
Mask 6 has one-prime neighbors 7,4,2,1, all strictly more expensive. Yet the two-prime move to 0 cuts its cost by a factor greater than 24. Thus individually optimal single-prime descent can stall even on a square-plus-one bank whose global optimum is the direct lift. With at most three primes this particular failure mechanism is impossible: every nontrivial cut, modulo complement, is a single-prime cut.

The table is reproducible without a root finder: set Q=M², P=p², and e_p=(Q/P)((Q/P)⁻¹ mod P). For mask S, reduce U(1−2∑_{p∈S}e_p) to (−Q,Q) modulo 2Q. Direct integer replay checks every square and sign congruence.

## 3. Comparison matrix from the short representatives

Orient each retained root positively and choose a reference root on each prime. Let σ_ip=±1 be the resulting local signs, w_p=log p, W=log M, and T=∑w_p². The signed comparison matrix is determined by the *arithmetic endpoints* alone:
```
G_ij = log gcd(v_i−v_j,M) − log gcd(v_i+v_j,M)
     = ∑_p w_p σ_ip σ_jp .
```
In particular G is positive semidefinite; sums and differences give complementary divisors. Reversing any representative conjugates G by a diagonal sign matrix. Neither the projective repair graph nor the height limit changes. For positive distinct roots ≤H, |G_ij|≤L=log(H/M), since each of the two complementary products is ≤sqrt(H). Use this formula for nonempty windows (any nonzero representative already exceeds M). The two-coin constraint additionally uses the *sizes* of the sums and differences, not merely their gcd.

If s branches lie in the window and T>L², then
```
s <= (W²−L²)/(T−L²).
```
Indeed ||G||_F²≥s²T (expand it as a sum over pairs of prime columns and keep the equal-column terms), whereas ||G||_F²≤sW²+s(s−1)L². This bound retains the actual prime weights, rather than just their number. For scale comparison, every even root has v²+1=kM² with k=1 mod 4 and k≠1; two distinct positive roots differ in squared size by at least 4M².

The gluing lesson is concrete: synchronize a complementary pair of cuts and carry its positive coefficients. Neither the local one-prime minimizer nor the signed comparison matrix alone determines the availability of a monotone global repair.

## Archive draws

- [Binary Golomb endpoint decoder](https://github.com/eliottcassidy2000/math/commit/a33c5f4ca9287b8e3458fa6a2bdfa52f098b9889): differences decode endpoints with positional marks. Here the pair of arithmetic difference and sum decodes a complementary cut, not both endpoints.
- [3-adic collision debt for Erdős #7](https://github.com/eliottcassidy2000/math/commit/c5e04626a1b8d6643e86f77fa28d0ff6ef2856aa): distinguish a genuinely repeated cofactor from one induced by projection. Here keep exact square-divisor certificates, rather than grouping by the number of flipped primes.
- [Equality in the Eulerian frontier bound](https://github.com/eliottcassidy2000/math/commit/df3d7734222ed7186adb1d678cadcfa6443af52f): ordered cuts have exact spanning costs. Here a heavier cut can remove every edge from a bounded-height one-prime move graph even though the full projective cube is connected.
