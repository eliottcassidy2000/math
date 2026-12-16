# The terminal phase ratio has no first inverse-log correction

Let R(L) denote the ratio of the two affine singular series four depths apart, after dividing by the five-log Mertens boost and the fixed-offset constants, in the [two-phase calculation](https://github.com/eliottcassidy2000/math/blob/6703ae7e5ab0d70d9f8b767d356bfca19bcd58e6/research/gilbreath-two-terminal-phase-affine-singular-series-ratio.md). Average its logarithm over X≤L≤2X, L≡3 mod 8. The geometric-mean exponent has the sharper expansion
```
mean log R(L) = −4 + 4*zeta(2)/(log X)^2 + O((log X)^−3).
```
There is **no** 1/log X correction. The neighboring-prime factors 1/3 and 1/5 cancel exactly the order at which the tail harmonic sum would give such a correction.

In fact for any fixed J≥1, the expansion is
```
mean log R(L)
 = −4 + (4/X) integral_X^(2X)
       sum_(j=1)^J [ (−1)^(j+1) j! zeta(j+1)/(log t)^(j+1) ] dt
       + O_J((log X)^(-J-2)).
```
This is a logarithmic mean of local arithmetic factors. No unproved statement about primes in almost all short intervals, prime-pair correlations, or actual consecutive-prime terminal blocks is used.

## 1. Separate the summable correction from the long harmonic window

Write s=p−L, and ignore odd s, since L is large and odd. Taking logarithms in the exact phase ratio, the crossing factors s=2 and 4 contribute respectively −log 3 and −log 5 when L+s is prime, up to O(1/X). For even s≥6 the term is
```
log((s−3)/(s+1))+4/(L+s)+O((L+s)^−2)
 = −4 L/[s(L+s)] + c_s + O((L+s)^−2),
c_s=log((s−3)/(s+1))+4/s.
```
Set c_2=−log 3 and c_4=−log 5. The c_s are absolutely summable with tail O(s^−2). Their entire sum is
```
C = 2 gamma − 3 − log 4.
```
Indeed with s=2n, n=3,...,N, the logarithms telescope to log[(3/2)(5/2)/((N−1/2)(N+1/2))], and the rational terms sum to 2(H_N−H_2). After taking the limit, include the two crossing terms.

For each even s, the quantitative fixed-modulus PNT in the class 3+s mod 8 gives the replacement of the mean prime indicator, with any of the weights used here, by (2/X) integral_X^(2X) of the same weight divided by log(t+s). The factor 2 is (spacing 8)/(phi(8)=4). The standard fixed-modulus prime number theorem is used in its strong asymptotic form; see the [fixed-progression prime-counting literature](https://arxiv.org/abs/1802.00085). To see the summed error for the harmonic weight, partial summation bounds its variation on the averaging interval by O(X/[s(X+s)]). After division by the sample size, the individual error is O(exp(−c sqrt(log(X+s)))/s). Splitting the summation at X and integrating the remaining tail shows that the total error is smaller than any fixed inverse log power. The summable correction terms have smaller errors by the same argument. All pointwise pencil errors O(log X/X) are also negligible here.

In the averaged c_s terms one may replace 1/log(t+s) by 1/log t with total error O(1/(X log X)), since sum |c_s| log(1+s/t)=O(log t/t). Their contribution is therefore (2C/X) integral_X^(2X) dt/log t, with no other inverse-log terms at fixed orders.

## 2. The missing term and the zeta coefficients

Put W_s(t)=t/[s(t+s)]. The elementary harmonic identity
```
sum_(s≥6 even) W_s(t)
 = 1/2 log t + 1/2(gamma−log 2) − 3/4 + O(1/t)
 = 1/2 log t + C/4 + O(1/t)
```
follows by subtracting the s=2,4 terms from the full even partial-fraction sum. The harmonic term after prime averaging is −(8/X) integral sum W_s(t)/log(t+s) dt. Expanding the denominator about log t, its j=0 term is −4−(2C/X) integral dt/log t. This cancels the entire summable contribution from section 1.

For each j≥1 the scaled Riemann sum gives
```
sum_(s≥6 even) W_s(t) log^j(1+s/t)
 = 1/2 integral_0^infinity log^j(1+u)/(u(1+u)) du + O_j(1/t)
 = 1/2 j! zeta(j+1) + O_j(1/t).
```
The integrand extends at zero, is integrable, and has integrable derivative, giving the mesh error. Substituting v=log(1+u) gives the standard integral of v^j/(exp(v)−1). After truncating finite geometric division of [log t+log(1+s/t)]^−1 at j=J, the remainder is bounded by the (J+1)st integrable moment divided by (log t)^(J+2). This proves the expansion.

The cancellation is not specific to four. For a fixed even shift h=2m in the same pencil model, normalize by the appropriate small-prime Mertens factors and constants. The crossing constants are −log(s+1) for even 2≤s≤h. For s>h, subtract the harmonic weight −hW_s and use the residual log((s+1−h)/(s+1))+h/s. The crossing constants cancel the numerator of the telescoping product, giving total residual m(gamma−log 2−H_m). The constant in the harmonic sum is exactly half of (gamma−log 2−H_m), so these terms again cancel. In a fixed odd class modulo a power of two the same proof gives the expansion with 4 replaced by h. The use of powers of two makes all even displacements fall in reduced prime classes.

Archive transfers: [Collatz stopping-time octaves](https://github.com/eliottcassidy2000/math/blob/92fc43e087f423cc68f3477e4c6503b4c9f745f5/04-computation/experiments/collatz_tau_spectrum_20261013.py) distinguish a logarithmic average from a pointwise phase; [paired-prime bracketing entropy](https://github.com/eliottcassidy2000/math/blob/92fc43e087f423cc68f3477e4c6503b4c9f745f5/05-knowledge/results/kaczynski_erdos25_failed_marginal_gluing_entropy_cost_20261214.md) warns against inferring fluctuations from marginals; [the Farey layer at 11](https://github.com/eliottcassidy2000/math/blob/92fc43e087f423cc68f3477e4c6503b4c9f745f5/05-knowledge/results/ford_farey_ferrers_harmonic_eleven_20261208.md) suggests keeping the missing small mass until the harmonic comparison is complete.
