# One sign at prime knots suffices for RH, and failure produces prime bursts

For the real Möbius–Bernoulli phase read
```
F(X)=sum_{n>=1} mu(n)/n * ((X/n)/(exp(X/n)-1)-1),
```
RH is equivalent to either of the following separately:
```
F(p) <= C_epsilon p^(-1/2+epsilon)  for all primes p and every epsilon>0,
F(p) >= -C_epsilon p^(-1/2+epsilon) for all primes p and every epsilon>0.
```
The prime arguments can instead be replaced by squares of positive integers. In both cases the error allowance may be taken with unit constant eventually, by giving up an arbitrarily small part of epsilon. A strictly eventual sign, without any allowance, is false even on the prime knots.

More quantitatively set B=1-sup_(rho) Re rho over the nontrivial zeta zeros. For every fixed B<b<0.95 there are arbitrarily large X with an interval of length at least a constant times X^(1-b/2), with endpoint X and lying on one side of X, throughout which F has magnitude >=X^-b and a prescribed sign. Both signs occur in separate such intervals. Each interval contains >> X^(1-b/2)/log X prime knots. Hence the sign obstruction, when it occurs, is not an isolated spurious sample. This does not estimate F on the whole prime sequence.

## Landau barrier without a sign hypothesis on Mobius

The Mellin transform of F is Gamma(1+s) zeta(1+s)/zeta(1-s) initially on -1<Re s<0, and its principal singularities at s=0 cancel. Removing the integral on (0,1) does not change any pole in Re s>=0. For 0<=s<1, the meromorphic continuation has no real pole: zeta has no real zero on (0,1), as seen from the alternating eta series, and Gamma has no pole there. Each nontrivial zero produces an uncancelled complex pole at s=1-rho, since the numerator is in the absolutely convergent Euler-product region. Complex-conjugate conventions for s do not change the argument.

Suppose for b>B that F(X)<=C X^-b eventually. Then G=C X^-b-F is eventually nonnegative. Its Mellin transform (starting from a sufficiently large fixed point) is analytic for Re s<0 since F=O(log(2+X)), and has a nonreal pole of real part <b. Consequently its abscissa of convergence lies in [0,b), and Landau's theorem for a nonnegative tail makes that real point singular. This contradicts the continuation above (the added exponential Mellin term has its only pole at b). The lower-bound case is identical using G=C X^-b+F. Thus X^b F(X) is unbounded in both signs for every b>B. Under RH the square-root-minus-epsilon estimate follows from contour shift as in the Bernoulli kernel note.

## Positive interpolation and long bursts

Absolute differentiation gives F''(X)=O(X^-2). Interpolate linearly between bracketing primes; the weights are nonnegative, and the error is O(X^(2 theta-2)) using theta=.525 from [Baker–Harman–Pintz](https://www.cambridge.org/core/journals/proceedings-of-the-london-mathematical-society/article/abs/difference-between-consecutive-primes-ii/2EF13261B3B25458A25F41ED74AA2FC2). At exponents below one-half this error is negligible, so either prime inequality gives the same continuous one-sided bound. Squares need only F'=O(X^-1), since nearest-square distance is O(sqrt X). Unlike higher-degree interpolation, neither reduction introduces negative weights into a one-sign test. If RH fails, some b<1/2 exceeds B and Landau contradicts the corresponding bound. Critical-line zeros ensure B<=1/2 even without RH, so the two prime signs follow from any b between 1/2 and .95.

For the burst claim, take a large X with F(X)>=2X^-b; choose the direction h that makes h F'(X)>=0. Taylor and the second derivative bound give F(X+h)>=2X^-b-C h²/X² for |h|<=X/2. All points within c X^(1-b/2) in that direction therefore have F>=X^-b. For negative values reverse the signed function. Since 1-b/2>.525, the published [short-interval prime lower count](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31) gives the asserted number of prime knots by subdivision. Constants in the interval length and prime lower count are independent of the particular burst.

## The unknown barrier sharpens both the clock and the bursts

Euler's barrier-relative interpolation also applies directly here. For every 0<beta<B, Mellin inversion on beta gives F^(k)(X)=O_(beta,k)(X^-beta-k), since differentiating the Mellin kernel only adds a polynomial in the frequency. At B=0 use the unconditional F''=O(X^-2) instead. For any increasing unbounded knot sequence with gaps O(X^(1-delta)) for some fixed delta>0, positive linear interpolation now costs O(X^-beta-2delta). If RH fails, choose beta just below B (or zero) so that beta+2delta>B, and take a one-sided sampled rate strictly between B and min(1/2,beta+2delta). The interpolated one-sided continuum rate is above B, impossible. Thus **either one-sided test works on any power-saving-gap knot sequence**, in particular every fixed integer-power and prime-power clock. No unknown B has to be chosen when specifying the test.

The same curvature gain thickens the prime bursts. Fix eta>0, choose a barrier-side derivative exponent beta within eta of B (zero when B=0), and take Landau points of size >=2 X^(-B-eta) in either sign. The favorable Taylor direction now gives an interval of length c X^(1-eta) on which that sign remains >=X^(-B-eta). For small eta this contains >> X^(1-eta)/log X prime knots. By a diagonal choice of eta the widths are X^(1-o(1)) and the heights X^(-B-o(1)) along separate sequences of bursts. This is not a density assertion over all scales.

Archive prompts: the one-sided unit reservoir (4d21a070), the compact 4-5 boundary-knot filter (830d3b67), and positive interpolation of integer areas at square knots (998946f8). They suggested keeping interpolation positive rather than only accurate, and allowing the derivative to choose the side of a burst.
