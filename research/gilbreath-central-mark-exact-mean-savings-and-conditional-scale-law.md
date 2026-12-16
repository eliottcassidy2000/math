# The central mark saves exactly a constant number of reads on average

Use [the exact Rule 90 scale spectrum](https://github.com/eliottcassidy2000/math/blob/aa40c9715cd6d875f36dc4cd68458b4611554bb5/research/gilbreath-rule90-scale-spectrum-exact-popcount-polynomial.md) and [the all-or-nothing central carry rule](https://github.com/eliottcassidy2000/math/blob/2b795da1fdbdda9be8cbf20445421011294abd53/research/ramanujan-gilbreath-central-pascal-support-no-adjacent-bits.md). In the two-value tape model take positive s uniformly in 1≤s<2^m, and compare the direct-read bill with and without the middle mark, keeping both endpoints in either case. Write W=popcount(3s). Without the middle mark the cost is 2^W−2. The savings S are 2^popcount(s) if s has no adjacent binary ones and zero otherwise. Let Q=2^W−2−S be the actual three-mark bill.

## Exact first moment and the rare scales that pay for it

The number of m-bit strings (allow leading zeros) having k isolated ones is binom(m−k+1,k), by moving the j-th chosen site left by j−1. Their weighted sum F_m(z)=Σ_k binom(m−k+1,k) z^k satisfies F_m=F_(m−1)+z F_(m−2), with F_0=1,F_1=1+z. In particular
  F_m(2)=(2^(m+2)−(−1)^m)/3.
Therefore
  E[S] = (F_m(2)−1)/(2^m−1) = 4/3 + [1−(−1)^m]/[3(2^m−1)].
The saving is exactly 4/3 for even m. Its probability is (F_(m+2)^Fib−1)/(2^m−1), where F^Fib has initial values 0,1, and is exponentially small. Thus a rarely useful mark has a nonzero mean value because its successful scales save exponentially many reads.

Evaluating the unconditional Rule 90 polynomial at z=2 yields
  (2^m−1) E[Q] =
  [5·3^m − 2·1_(m even)·3^(m/2)]/3 − 2·2^m − F_m(2) + 2.
In particular E[Q]=(5/3)(3/2)^m−10/3+o(1); 10/3 separates into two endpoint reads plus 4/3 mean middle saving.

## Two inequivalent ways to sample useful scales

For a useful scale drawn uniformly, k is centered at m(1−1/√5)/2+O(1). If sampled instead in proportion to how many reads it saves, k is centered at m/3+O(1), with variance 2m/27+O(1). In both cases this follows by differentiating the dominant root λ(z)=(1+√(1+4z))/2 of the weighted recurrence: the probability generating function of k uses weight z=1 or z=2 respectively, and (z d/dz)log λ=(1−1/√(1+4z))/2, with second logarithmic derivative z/(1+4z)^(3/2). The second root is strictly smaller in absolute value near these two positive arguments, so differentiated errors are bounded. Removing the all-zero string does not affect these asymptotics.

There is also an exact conditional count at fixed apex weight. For w=2k>0, the number of useful scales with W=w is binom(m−k+1,k), because adding s+2s is carry-free. No odd w can be useful. Divide by the coefficient of z^w in the full spectrum polynomial. For even w with w/m→t in (0,1), conditional useful probability is
  exp( −m[ H(t) − (1−t/2)H(t/(2−t)) + o(1)] ),
where H is binary entropy with natural logarithms. Indeed the main polynomial coefficient has exponent H(t) by Stirling. The correction coefficient bounded at radius r=t/(1−t) has an exponentially smaller base: sqrt(1+r+r²)<1+r. Combining with the isolated-position count gives the formula.

This is the binary-scale version of the [gap-versus-joint-start sampling distinction](https://github.com/eliottcassidy2000/math/blob/708f2c5e438535bb6b3bbb676d670d640cae33e9/research/gilbreath-wheel-sampling-sharp-chernoff-and-prefactor.md): size weighting changes which witnesses are typical. In the present case the weighted Fibonacci recurrence gives an exact constant, not an independence heuristic. All claims concern the promised two-value model, not general Gilbreath rows or actual primes.

Finite check: for m=1,2,3,4 the summed savings are 2,4,10,20 and the summed three-mark direct-read costs are 0,2,20,78.
