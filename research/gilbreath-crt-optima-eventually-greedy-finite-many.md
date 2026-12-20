# Every exact optimal CRT bank is eventually greedy, and there are finitely many

The [compactification theorem](https://github.com/eliottcassidy2000/math/blob/4246a9b104248446c9417c07935867b9b6df4137/research/gilbreath-crt-exact-supremum-compactification.md) realizes the length-23 crossover by an infinite bank. [Euler's fourth forced prime](https://github.com/eliottcassidy2000/math/blob/d3604854300bb9fac967af323fb80e90e5f78ede/research/euler-gilbreath-crt-fourth-forced-prime.md) sharpens the common prefix. Without locating a numerical entrance, one can now prove **every exact maximizer eventually follows the strict greedy rule; the set of maximizers is finite and nonempty.** The argument forces separation of the prime scales before using short intervals.

## Missing intermediate primes force descending blocks

Fix an exact optimizing bank. Keep the certified finite prefix. For two other selected weights u≥v>0, a missing prime of weight w just below u+v can replace them, with leftover mass dispersed. The [negative pair-product coefficient](https://github.com/eliottcassidy2000/math/blob/0e8d121d811ff6e8ab68f9d4147d558b2ad40105/research/gilbreath-carrier-crt-sharp-reciprocal-budget.md) favors the more unequal pair (w,u+v−w). Dispersion is not free, so the replacement must leave a sufficiently small remainder.

For fixed other factors, let w=u+v−r with 0≤r<v. The gain of replacing (u,v) by (w,r) is at least (w−u)(v−r)/8 by itself; this may be too small if w is close to u. Instead restrict to w near u+v: require r≤η v where η>0 is fixed sufficiently small. Then the gain is at least (1−η)²v²/8. The further dispersion cost of the r slot is at most 18r². For η=1/32 the gain exceeds the cost. Thus the precise missing-prime rule needed here is

    if u+31v/32 ≤ w ≤ u+v, and w is available, it belongs to the optimizing bank.

The score improvement is at fixed budget; it contradicts the compactification theorem's optimality over generalized states as well as over ordinary infinite banks. The two weights involved are outside the mandatory prefix; the descending argument below stops before reaching that prefix.

Write P=p−27 for shifted prime coordinates. If two selected weights u=1/P≥v≥δu occur at an arbitrarily large P, the rule forces all primes with shifted coordinates in

    [1/(u+v), 1/(u+(31/32)v)].

This gives a full interval of fixed positive relative width (depending only on δ), at scale between P/2 and P. We show that such an interval of selected primes propagates down to a fixed floor, forcing too much reciprocal mass.

If a filled interval is [L,H] with relative width at least κ>0 and H large, select primes at shifted coordinates just above L and just below H. Any prescribed positive relative subinterval contains primes for all sufficiently large coordinates, by the [ordinary short-prime-interval theorem](https://doi.org/10.1112/plms/83.3.532). More usefully, one can choose any two distinct primes in the filled interval with both coordinates arbitrarily close (in relative terms) to any interior level Z. Applying the missing-prime rule to such a pair forces the entire common interior interval [0.501 Z,0.507 Z] for all sufficiently large Z: at equal coordinates Z the rule would give [Z/2,32Z/63], and the two constants are strictly inside that interval. If this rule were used repeatedly in that form alone, the filled intervals could shrink in relative width. To avoid that, choose Z close to both endpoints and throughout a central portion of the filled interval. The resulting intervals overlap (or, equivalently, take the union over a continuum of Z with the required primes at each Z). This increases the relative width downward rather than shrinking it.

Here are uniform details. Use log coordinates. The just-proved rule says that from any log interval [l,h] of filled prime positions one obtains all positions in

    [l+e+log(0.501), h−e+log(0.507)]

provided its width is at least 2e and the lower end is above a fixed floor. At every log level in [l+e,h−e], find two distinct primes in a sufficiently small relative neighborhood inside the filled interval; the neighborhood can be chosen uniformly using e. The new width is the old width plus log(0.507/0.501)−2e. Fix e smaller than one quarter of this log gain and smaller than one fourth of the initial width (the latter has a positive lower bound for v/u∈[δ,1]). Thus the widths grow by a fixed positive amount at each iteration, while both ends decrease by fixed amounts <1 per step in absolute value. Starting at arbitrarily large P, before reaching the fixed floor the intervals become wider than 2, and thereafter consecutive intervals overlap. When the lower endpoint first straddles the floor, the union contains every prime shifted coordinate between a fixed lower constant and an upper endpoint tending to infinity with P. This is impossible for a bank of bounded reciprocal mass, by divergence of the prime reciprocal sum. All constants may depend on δ and the certified prefix but not on the optimizer.

Therefore for selected appended weights in decreasing order, x_{n+1}/x_n→0. Equivalently the prime denominators at an optimum eventually separate by a factor tending to infinity. This rules out the scenario in which a slowly thinning selected tail would leave the next greedy reciprocal cutoff behind primes already used.

## Entering the eventual rule and finiteness

Let S_n be the prefix mass through x_n, and m_n the remaining actual mass of the optimizing set. Separation gives m_n≤2x_{n+1}=o(x_n). Its affine fractional cap is t_n=U_n/V_n. The infinite-bank score is zero and differs from U_n−V_n m_n by at most 18m_n². For each product this follows from the elementary product bound 0≤∏(1−y_i)−1+Σy_i≤Σ_(i<j)y_i y_j, then sum the absolute signed coefficients. The prefix slope remains bounded below by 0.4 (adding each weight updates V by −Wx, with W<0). Consequently t_n∼m_n and t_n<x_n for all sufficiently large n. All primes above the reciprocal cutoff are unused, t_n→0 and the other [eventual greedy theorem](https://github.com/eliottcassidy2000/math/blob/a7e7ab69eca879f3b3b80274ceaacd4630c8a0d6/research/gilbreath-crt-asymptotic-forced-prime-recursion.md) hypotheses hold. The actual optimizing remainder is within the cap: a single fractional slot of mass m_n majorizes its tail, so U_n−V_n m_n≥0. The theorem forces every subsequent choice. This is entrance along the optimizer, not a certificate that the fourth numerical slot already lies in the greedy regime.

Finally the exact maximizers constitute a nonempty compact subspace of the generalized marked states at the exact mass and zero advantage. The no-diffuse theorem ensures these are all genuine banks. Each optimizer is isolated in this subspace: fix its marks up through a finite prefix at which the eventual greedy theorem applies, and the optimizing continuation is unique. A compact discrete space is finite (cover by its singleton neighborhoods). This provides a finiteness conclusion without ever needing to decide equality of exact infinite sums belonging to different finite prefixes.

Scope: the fixed-length, fixed-carrier CRT optimization, not consecutive-prime attainment or unrestricted Gilbreath.
