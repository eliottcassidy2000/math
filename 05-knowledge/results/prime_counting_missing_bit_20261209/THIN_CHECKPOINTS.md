# Thin radix-four checkpoints: the bit can be read or forced by history

This is a companion to the one-bit barrier criterion in README. It adds the actual mod-4 prime race as the second rail, and uses a short-interval estimate to thin the grid by another logarithmic factor. It is not a proof that actual barrier bits stay zero.

## Literal half trace and a physical blindness check

Use the exact integer baseline B of README and E=pi−B. Put R=pi(x;4,1)−pi(x;4,3) and T=[[E,R],[R,E]]. Its two eigenline readings U=E+R,V=E−R are integers. At any modulus M a power of 2 (M≥2), the pair of eigenline readings modulo M forgets exactly the simultaneous M/2 shift of (E,R). The half-trace E detects it. If one removes M/2 actual primes in class 1 mod 4 from a candidate record at sufficiently large x, E and R both drop by M/2, so both shadows agree modulo M but E differs. This is a control on what the observer can distinguish, not an alternative prime distribution or a bound on the race.

## Endpoints at step 2^k k²: count unwrapping **without** the bit

On [4^k,4^(k+1)] with k≥2 use integer step h=2^k k², including both endpoints. For x≥2,
\[
 U+B-1=2\pi(x;4,1),\qquad V+B-1=2\pi(x;4,3).
\]
Thus for each cell (a,b] the shadow differences and baseline recover each doubled increment modulo M, separately. Choose
\[
 M=4\cdot 2^k\operatorname{pow2ceil}(k).
\]
The [Montgomery–Vaughan Brun–Titchmarsh bound](https://doi.org/10.1112/S0025579300004708) on an interval of length h gives, for either class,
\[
 \Delta\pi_{4,\pm1} < \frac{h}{\log(h/4)}
 \le \frac{2^k k}{\log 2}<M/2.
\]
A shorter final cell fits inside one of length h. The canonical even residue, divided by two, is therefore the exact class increment. This uses **half the sufficient modulus obtained by the same rounding rule for the total-prime bound**: class-by-class gluing is doing work. It is not a claim about the smallest modulus at every individual k. Anchor both counts at 16 and carry them across shared shell endpoints. The race error need not be bounded or predicted. An elementary option with larger modulus is to bound each increment by the number of integer slots.

For comparison, monotonicity alone interpolates E from its true endpoint values: \(E(a)-(B(t)-B(a))\le E(t)\le E(b)+(B(b)-B(t))\). Baseline variation over a cell is O(2^k k), so endpoint control at the von Koch scale suffices. The grid has O(2^k/k²) checkpoints per shell.

## The independent one-bit barrier also works on this thinner grid

This is a separate assertion: suppose we observe only the barrier bit of README at the grid knots, not the two class shadows. Choose a dyadic width \(W=2^c M\), c≥0 common to all shells. For any cell, the total-prime Brun–Titchmarsh bound gives \(\Delta\pi<2h/\log h<3\cdot2^k k\). The baseline construction gives \(\Delta B\le h/\log(4^k)+1<3\cdot 2^k k\). Since both are nonnegative, \(|\Delta E|\le\max(\Delta\pi,\Delta B)<W\). So the error cannot jump between different zero-bit bands, precisely as on the square grid. Within a cell the monotone interpolation bound controls unsampled integers at the same scale. Hence one zero barrier bit at every knot of this thinner grid, for some c, is still equivalent to RH. The number of checkpoints is now smaller than the square grid by a factor of order log² X. This uses Brun–Titchmarsh in the lifting and interpolation, not in proving that the bits are zero.

The two protocols are alternatives, not a combined requirement. An isolated pair of shadows lacks a bit. Their legal history forces the bit if a starting count is supplied. If only the barrier bits are available, the short-interval bounds ensure that the verified branch cannot switch unnoticed. None of this yields an unconditional RH-scale discrepancy bound.
