# Exact universal positive offset banks at orders five and six

The [exact minima through order four](https://github.com/eliottcassidy2000/math/blob/be29ddd2257870cc810a593c11687834ceb4ff21/research/littlewood-gilbreath-exact-minimum-universal-positive-offsets-depth-two.md) extend two more steps. Here x_0=0 and the offsets are increasing integers; every ordered subset of r+1 offsets must have strictly positive signed r-th difference for each 1≤r≤R. This is a guarantee before consecutive-prime subset selection, not a bound on where the selected primes occur.

| Maximal order R | Common start | Tail rule |
|---|---|---|
| 5 | 0,1,3,7,19,63,271,1311,… | x_j=5x_(j−1)−44 for j≥6 |
| 6 | 0,1,3,7,19,63,271,1443,… | x_j=6x_(j−1)−183 for j≥7 |

Both tables minimize every final offset uniquely among prefixes of that length. The two new constraints do **not** bind the first time they become available: at their first eligible site the preceding order is stronger.

## Why the earliest block and the last two sites suffice

Fix the final site x_j. The penultimate coefficient is negative, so it takes x_(j−1). Among the remaining sites pair each negative coefficient with the following positive one. Holding the positive index i fixed, the negative index takes i−1. If the cost Ax_i−Bx_(i−1) is increasing throughout its eligible range, the earliest possible pair minimizes it. Moving all pairs to their earliest slots is compatible; leading unpaired positive coefficients take x_0.

For order five the two pairs are (B,A)=(1,5),(10,10). Both costs increase strictly under the preceding order-two condition x_(i+1)≥2x_i+1. The exact fifth-order constraint is therefore
```
x_j ≥ 5x_(j−1) − 10x_3 + 10x_2 − 5x_1 + 1.
```
For order six there is a leading x_0 and pairs (6,15),(20,15). The first pair is increasing by order two. For the second pair, its change after a one-step shift is 15x_(i+1)−35x_i+20x_(i−1). Order three bounds this below by 10x_i+20x_(i−1)−45x_1+15, strictly positive for every eligible i≥4 by order two. Thus the exact sixth-order constraint is
```
x_j ≥ 6x_(j−1) − 15x_4 + 20x_3 − 15x_2 + 6x_1 + 1.
```

## Early perturbations cannot buy a lower tail

Write x_1=1+A. Introduce nonnegative slack B,C,D,E by expanding the lower-order constraints through j=5. Relative to 1,3,7,19,63 the successive deviations are
```
A
2A+B
4A+2B+C
9A+6B+3C+D
28A+18B+12C+4D+E.
```
The fifth-order affine offset changes by −(25A+10B+10C), but at j=6 it is preceded by five times the last displayed deviation. Any early perturbation therefore increases x_6, by at least 115A+80B+50C+20D+5E. Its later deviations satisfy a recurrence multiplying by five and subtracting that same offset change. The first positive lower deviation is already larger than the amount subtracted, so it remains strictly positive. A perturbation first introduced in the tail propagates by the positive multiplier as well.

For order six carry that same x_6 deviation, with an additional nonnegative slack F. The sixth-order offset changes by −(79A+65B+25C+15D). At j=7 six times the x_6 deviation dominates that penalty, and the same propagation establishes uniqueness. With zero slacks the declared active tail bound dominates at every later step: order five overtakes order four once x_(j−1)≥31, and order six overtakes order five once x_(j−1)≥139. The shorter prefix inequalities follow by substitution. Exhaustive evaluation of the first 14 sites verifies all 16,354 relevant ordered subsets across the two banks; the argument above covers all lengths.

These lower spans reduce the size of the constructed offset menu. They say nothing about the physical first-drop pair minimum or the leading Gilbreath column.
