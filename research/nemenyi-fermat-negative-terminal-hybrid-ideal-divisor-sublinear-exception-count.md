# Sublinear uniform terminal and exceptional-rung bound for the skew Fermat quartic

22 December 2026. Combines Erdős's [effective fixed-coefficient ESS/Matveev theorem](https://github.com/eliottcassidy2000/math/blob/707e4aa47bce0d40b24734d14da9b27232b85686/research/erdos-fermat-fixed-coefficient-eventual-coprimality-sunit-negative-height.md) and Euclid's [complementary-divisor terminal parametrization](https://github.com/eliottcassidy2000/math/blob/7fb36f861c6a1d926be17c9b69b8d7e38db81437/research/euclid-fermat-negative-vieta-divisor-monoid-sieve-density-and-davenport.md). The new point is a *second* bounded multiplicity, in a real quadratic ideal carrier. Combining two different fiber bounds reduces the exponent of the worst-case terminal count from 1 to 1/3.

**Theorem.** For every integer b>=7, the number of sorted smaller-root negative Vieta terminals is O_epsilon(b^(1/3+epsilon)) for every epsilon>0. For b=1 mod3, the number of exceptional Fermat rungs is consequently O_epsilon(b^(1/3+epsilon)), with an effective, very large absolute constant from the earlier S-unit theorem (and the usual divisor bound constant depending on epsilon). This improves the previous linear terminal-orbit count and the direct ESS count of possible (terminal, rung) pairs. However, the earlier effective negative-rung height ceiling already implies the stronger O((log b)^2(1+log log b)) bound for the number of DISTINCT exceptional rungs, since positive basins contribute only an absolute constant. The new improvement is for the number of actual terminal orbits and their solution incidences, not that distinct-rung bound. No statement that every rung is coprime or that there are exactly five Fermat primes is implied.

## 1. Two marked fibers

The terminal data are integers I>=3, h=(b-I)/64>=1, x>=y>=1 satisfying
    x²+y²−Ixy+x+y=−h,
with x the smaller root when y,I,h are held fixed. Hence
    (I−2)y²−2y<=h, x²<=y²+y+h.
In particular x,y=O(sqrt b) absolutely, including I=3 or4 (use y²−2y<=h). If I>=5 then y²<=h/(I−4).

**Fix y, vary I and x.** The complementary divisor identity gives
    1+64xy | D_b(8y)
where D_b(T)=T⁴+8T³+bT²−8T+1. Its positive right side is O(b²) for terminal y. The chosen positive divisor 1+64xy recovers x uniquely, then the conic recovers I uniquely for the fixed b,y (denominator 1+64xy). Thus for each y there are at most tau(D_b(8y))=O_epsilon(b^epsilon) terminals, uniformly in y.

**Fix I, vary x and y.** Use a different arithmetic carrier. Put u=(I−2)x−1, v=(I−2)y−1 and lambda=(I+sqrt(I²−4))/2. Then
    u²+v²−Iuv=−h(I−2)²−(I−2)=−N,
    alpha=u−lambda v, Norm(alpha)=−N.
The equality follows by expanding the shifted conic; lambda is an algebraic integer, with conjugate lambda^(-1). Since I>=3, I²−4 lies strictly between (I−1)² and I², and the field is real quadratic. Distinct (x,y) give distinct alpha. The principal ideal (alpha) is an integral ideal of norm N. Here 1<=N=O(b³).

In ANY quadratic number field, the number of ideals of a given positive integer norm N is at most tau(N): at a split rational prime p^e it is e+1, at a ramified prime at most one, and at an inert prime at most one (only even exponents allowed). The ideal count does not assume principality or a known class group.

For each ideal, all generators differ by a unit. The coordinate bound and lambda<=b bound both real conjugates of alpha by C b^(5/2); since the norm is a nonzero integer, the absolute value of either conjugate is also >=(C b^(5/2))^(-1). Consequently the logarithm of the first absolute embedding lies in an interval of length O(log b), independent of the discriminant. Two distinct generator magnitudes in that interval are separated by at least log(phi), where phi=(1+sqrt5)/2: the ratio is a quadratic unit; after sign and inversion its first real value t>1 has integral trace t±1/t, which forces t>=phi. At most two generators have the same absolute value. Thus each ideal supports O(log b) terminal generators. This establishes
    # terminals at fixed I <= O(tau(N) log b)=O_epsilon(b^epsilon)
uniformly, without a fundamental-unit computation. Notice that this is the actual ideal fiber, not just the norm count.

## 2. The hybrid split

Take a real cutoff B=max(8,b^(1/3)). For I<=B there are at most O(B) integer I, each with the quadratic ideal bound. For I>B, the terminal inequality yields y<=C sqrt(b/B), and each y has the complementary-divisor bound. Hence
    T_b <= O_epsilon((B+sqrt(b/B)) b^epsilon)
         = O_epsilon(b^(1/3+epsilon)).
The harmless logarithmic factor and both divisor bounds can be absorbed by taking smaller epsilon in the two fiber estimates. If desired the elementary maximal divisor bound gives the more explicit form b^(1/3) exp(O(log b/log log b)). This is a worst-case bound, in contrast to Euclid's average B log² B count across coefficients.

As a sanity check the norm identity for terminal b133, I5,h2,x2,y1 gives u5,v2, quadratic norm 25+4−50=−21=−2·3²−3. There was no requirement that the quadratic ideal be primitive.

## 3. Consequence for the count of possible Fermat rungs

For b=1 mod3, the earlier Vieta reduction rules out the zero basin and the whole-quartic prime case. Erdős used the two-variable ESS bound P=exp(23·12^6) on positive dyadic solutions and the rank-two ESS bound W=exp(3·18^9)+3 on distinct dyadic values in each negative terminal orbit (including degenerate subsums). These bounds are independent of b, I and terminal. Together with the two early rungs, the exceptional-rung count is bounded by 2+P+W T_b. Our hybrid fiber estimate thus replaces the earlier O(b) direct terminal-weighted ESS bound by O_epsilon(b^(1/3+epsilon)). For distinct exceptional rung indices alone, the negative height ceiling is stronger, as noted above. The gain here is the number of marked terminal searches that need to be performed. The constants remain enormous, and the stronger finite modular certificates are indispensable at practical b.

A complementary average consequence follows from Euclid's terminal census over all b=1 mod3 up to X: for any function w(X)->infinity, all but O(X/w(X)) such coefficients have O(w(X) log²X) terminals, hence that order of exceptional rungs. This is only a counting statement, not a density-one coprimality claim.

The fixed-I refinement also retains the I dependence in Erdős's real-height argument: in the three logarithms for the negative recurrence, the height of lambda is O(log I), while that of the leading coefficient divided by I−2 is O(log b). Thus the same Matveev lower bound gives k <= C log b log I (1+log(k+log b)), provided the large-index argument applies; in the small-index case one directly has k=O(log b+(log b)log I). Consequently every negative-basin exceptional rung satisfies the more precise
    n = O(log b log I (1+log log b)).
This is sharper for small I (fixed I gives O(log b log log b)), and recovers the uniform square-log bound for arbitrary I. This does not yield a short enough window uniformly to interchange the profinite and ordinary coefficient limits.

## Three earlier archive mechanisms

- [Marked golden gluing as primitive quadratic ideals](https://github.com/eliottcassidy2000/math/commit/408a541f989932adf0f9c56087e5571ad7c7d55a): the root phase is an actual ideal and its multiplicity differs from mere norm support. Here the ideal count must be multiplied by the number of actual generators within the terminal box.
- [2047 Pell class obstruction and marked-89 infinite family](https://github.com/eliottcassidy2000/math/commit/c5f193b8e5bcfb3b631a0543c2a32dfedfd4bcd4): a norm point records which prime ideal is principal. Our bound grants every ideal, then uses the spacing of genuine unit multiples, so it remains valid without assuming a class vanishes.
- [110-halving Collatz reduction to two marked narrow ideals](https://github.com/eliottcassidy2000/math/commit/21461297c9d3d2708e6d01ebf7164f961259b0eb): the Pell norm carrier and marked integer points are separated by a unit clock. Here the terminal condition yields a bounded real archimedean clock, which can be priced even before the odd-prime synchronizer.

This exponent saving concerns terminal representatives and their marked exceptional-rung incidences per fixed quartic, not the best bound on distinct rung indices. It does not prove the Fermat prime conjecture.
