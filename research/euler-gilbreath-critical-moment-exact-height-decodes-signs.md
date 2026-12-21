# The exact excursion height recovers the sign profile in the Poisson window

The [coarse-height limit](https://github.com/eliottcassidy2000/math/blob/4c730a7dc54e0b987f0293ebb54d34aa051fd688/research/gilbreath-excursion-critical-moment-point-process-coarse-height.md) loses orientation information. The integer height has the opposite behavior: for each fixed K and all sufficiently large r, it uniquely decodes **every profile with at most K minority primes**, within that class. Under the [critical moment tilt](https://github.com/eliottcassidy2000/math/blob/eda902a3e437aa08fe83493cbe9f6b9a77777e58/research/euler-gilbreath-excursion-height-poisson-moment-window.md), one decoder succeeds with probability tending to one.

Let Q be the known prime bank, n its number of factors, and m the minimum height after removing the forced common factor P. Let D be the product of the minority primes. For k≤K, D≤(6r+2)^K. From the [unequal-bank estimate](https://github.com/eliottcassidy2000/math/blob/ea844bbdf6fe17da3b83683694a35a6d0bc7bfe7/research/gilbreath-excursion-random-sign-height-half-normal-and-extreme-moments.md),
```
m = κ Q/D + O(nD),
κ=2/5 if the majority bank is B, κ=1/2 if it is A.
```
Invert it: the correct candidate κQ/m differs from D by O(n D³/Q). This tends to zero uniformly at fixed K. The candidate from the other orientation is therefore within o(1) of 5D/4 or 4D/5. The former is at least 1/4 from an integer since D is odd. The latter is at least 1/5 away since 5 is outside the growing bank. Thus exactly one candidate lies within 1/10 of an integer. Choose that orientation, round to recover D, and read the minority set by testing divisibility of D by the known primes. This is recovery of a subproduct of a supplied list, not a general factoring algorithm.

The same decoder works uniformly for D=o((Q/n)^(1/3)); more conservatively one can use D≤(6r+2)^floor(log r), which still meets that restriction. Since the critical minority count converges to a Poisson law, it is tight and lies below floor(log r) with probability tending to one. Therefore exact-height decoding succeeds asymptotically despite the limiting ambiguity of the coarse real statistic.

For fixed K and an absolute constant c>0 sufficiently small, decoding remains valid even if the reported height has additive error at most c Q/(6r+2)^(2K). This follows by bounding the change in κQ/m by a constant times D² times the height error divided by Q. The residue separation is in the inverse coordinate, not a claim that the coarse limiting distributions have disjoint support.

The mathematical point is that the lost orientation is not an information deficit of the exact integer model: the two competing inverse values lie on different fractional lattices. None of these statements concerns simultaneous occurrence of prime tapes.
