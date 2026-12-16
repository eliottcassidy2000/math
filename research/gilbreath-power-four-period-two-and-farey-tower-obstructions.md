# Beyond the first mixed carry: period two, modulo 15, and a Farey obstruction

The [comparable-height prime split](https://github.com/eliottcassidy2000/math/blob/cdbd79656a666cc61c4bb91c5f5be94ed79c02e8/research/gilbreath-power-four-comparable-height-prime-split.md) treats arcs shorter than 1/5, where the carry sign is constant. For powers-of-four amplitudes the next arc lengths can also be controlled: up to 5/21 the **only** new possibility is an alternating carry. For taller towers a different counting argument reaches the larger arc bound 1/3.

As in the [common-start wheel model](https://github.com/eliottcassidy2000/math/blob/6e264a5a403605a1ed18aea0723d7162b973da7b/research/gilbreath-four-phase-common-start-amplitude-circle-exponent.md), n is the number of entries in each rail, k is the number of amplitudes 1,4,…,4^(k−1), and Q=4^(k−1). For a prime p with a unit center g, the continuum positions (x_j=1/2+4^j u\pmod1), where u=1/(4g) on the p-point grid, must lie with 0 in an arc of length

    δ(t) = 3/4 − 1/(4t) + O(1/p),       t=p/n.

The harmless O(1/p) includes the common displacement of the finite shifts relative to the continuum. This formula is used only in the stated p/n ranges, away from boundary values. Neighboring multiples of four handle the other lengths by sandwiching. The conclusions below are lower bounds on common-center height, not CRT upper bounds or simultaneous prime occurrences.

## 1. The second phase band has only two orbits to check

Lift a containing arc through zero to [-a,b], where a+b=δ. For δ<5/21, the recurrence on every input position is (x_{j+1}=4x_j-\varepsilon_j/2), with \(\varepsilon_j\) the sign of x_j; there are no other jumps or zero inputs.

Suppose both carry signs occur among the inputs and two consecutive inputs are positive. The second positive input must be at least (1/2−a)/4 in order that its successor stay in the arc. Thus (16b+a≥5/2). A negative input somewhere requires (b+4a≥1/2). Add the first inequality to five times the second to obtain (21(a+b)≥5). Reflection excludes a consecutive pair of negative inputs at the same threshold. Hence for δ<5/21 the input signs are all equal or alternate. The threshold for a third pattern really is 5/21, as witnessed by the period-three positions (19,13,−11)/126 (signed itinerary ++−). The alternating orbit itself has positions ±1/10, with span 1/5.

For a fixed sign the phase grid is near (u=\pm1/3), as before. Thus no new fixed-sign obstruction or permission appears within this arc band: its local threshold in the residue class (p\equiv-c\pmod3), c=1,2, remains (t>1/3+4c\lambda/9) when Q/n→λ. In this whole range the more favorable direction of the grid approach is unchanged, since δ<1/3.

For alternation reflect, if needed, to start positive, and write (u=3/5+w/Q\pmod1). Then the lifted positions are (x_j=(-1)^j/10+4^j w/Q). Put h=δ−1/5. With k growing, the exact limiting window for w is

    [-4h,h]  if k is odd,       [-h,4h]  if k is even.

Indeed earlier positions approach the two endpoints ±1/10. For a positive displacement w and positive final position, that final position moves the upper wall by w. If the final position is negative, the preceding positive position moves the upper wall by w/4, and the final position itself only requires w≤δ, weaker than w≤4h in this band. Reflection gives the negative displacement constraint. Finite-length width errors go to zero uniformly on bounded w. Conversely, within these strict limits all input signs are as prescribed: shifting any input before the final one moves it by at most h<1/10. Thus the recurrence indeed describes a valid orbit and the span test is sufficient.

For p≠5 let ρ∈{1,2,3,4} be (3p\bmod5). The nearest points below and above 3/5 are respectively ρ/(5p) and (5−ρ)/(5p) away. The side with width 4h always gives the weaker constraint (with one possible tie), so put (r=\rho) if k is odd and (r=5-\rho) otherwise. The alternating route is possible just when, to leading order,

    (Q/p) r/20 < δ(t)−1/5,
    equivalently t > 5/11 + rλ/11.

The strict asymptotic tests are uniform away from boundary lines. Below 5/11 the alternating route has insufficient span; below 3/7 neither route is possible.

**Comparable-height lower exponent.** For λ=lim Q/n in (0,∞), put

    b_(c,r)(λ) = min(21/43,
                       max(3/7, min(1/3+4cλ/9, 5/11+rλ/11))).

Below (21/43=1/(3-4(5/21))), the class with these c,r loses its unit phases exactly below this clipped threshold, away from the boundaries. In particular

    liminf log(g_min)/n ≥ (1/8) sum_(c=1,2; r=1,…,4) b_(c,r)(λ).

CRT makes the classes modulo 3 and modulo 5 independent, and the fixed-modulus prime number theorem gives equal densities 1/8. Tower parity exchanges the r labels but does not change the average. This improves the earlier capped cutoffs at 5/11. If Q/n→∞, both phase windows lie within O(1/Q) of rational centers of denominator 3 or 5, so they miss all unit grids in the band and the lower exponent is at least 21/43. Direct phase enumeration agreed with the two-window formula in 608 finite cases separated from the dividing lines.

## 2. At quadratic tower height, Farey spacing forces exponent at least 3/5

Assume now (liminf \log Q/\log n≥2). Discard later amplitudes if necessary, retaining (Q'=4^{k'-1}=n^{2+o(1)}) with Q'≤Q. A common center for the full tower must work for this prefix. Fix any δ_0<1/3 and consider primes whose available arc length is below δ_0 by a fixed margin. The lifted jumps are still ±1/2 because the largest possible displacement is 4δ_0<3/2.

For some fixed r_0 chosen large enough, no containing arc of length at most δ_0 can admit **both** a run of r_0 positive input signs and a run of r_0 negative input signs. In fact the positive run, iterated backwards with its final input at least (1/2−a)/4, gives

    b ≥ 1/6 − 4^(−r_0)(1/6+a).

A negative run gives the reflected bound. Adding forces

    δ ≥ (1/3) (1−4^(−r_0))/(1+4^(−r_0)),

which tends to 1/3. Hence each allowable sign word avoids at least one of the two constant runs of length r_0. Counting just disjoint blocks of length r_0 bounds the total number of possible sign words by (O_{r_0}(\gamma^{k'})) with (gamma=(2^{r_0}-1)^{1/r_0}<2). Each word places u in an interval of length O(1/Q'), since solving the affine recurrence backwards leaves only x_(k'−1) uncertain in a bounded real interval. The set of phases thus has a cover independent of p by (O(Q'^{\log_4\gamma})) such intervals.

Distinct reduced fractions with denominators ≤n differ by at least 1/n². Each covering interval holds O(1+n²/Q') distinct rational phases, and a nonzero u with prime denominator identifies that prime. At most (n^{2\log_4\gamma+o(1)}=o(n/\log n)) primes in this band can therefore have any unit phase. The sum of their logs is o(n). All the other primes through any fixed (t<3/5) must divide g, because (δ(t)<1/3). Letting t increase gives

    liminf log(g_min)/n ≥ 3/5.

The two mechanisms are distinct: the first checks grid distances to finitely many rational centers, while the second counts all possible finite carry addresses even when the phase set is no longer a pair of windows. None of this estimates the number of actual prime runs.

Archive comparisons: the [signed Collatz compactification](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-split-compactification-survivor-boundary.md) keeps a long itinerary separate from the integer actually reaching the boundary; the [renormalized Witt clock](https://github.com/eliottcassidy2000/math/blob/406ab9e46159bfd6916bab3a6542228e347463bd/research/rh-witt-moving-cutoff-renormalized-integral-clocks.md) explains why the retained degree scale must move with precision; and the [24/25 signed clock atlas](https://github.com/eliottcassidy2000/math/blob/6d16e1d2af57e159d30215de22db2308337aaaf6/05-knowledge/results/twenty_four_twenty_five_signed_clocks_20261209/README.md) separates a continuous sign margin from what a discrete knot can certify.

## Interpolation in the height exponent: an explicit entropy staircase

The Farey proof also gives quantitative intermediate lower bounds, rather than only the two endpoints. For integer r≥2 define

    δ_r = (1/3)(1−4^(−r))/(1+4^(−r)),
    t_r = 1/(3−4δ_r),
    d_r = log(λ_r)/log 4,

where λ_r is the unique number in (1,2) satisfying (\lambda_r^r=1+\lambda_r+···+\lambda_r^{r-1}). If

    liminf log(Q)/log(n) > 1/(1−d_r),

then the forced primorial lower exponent is at least t_r. The same conclusion holds at equality if (Q≥n^{1/(1-d_r)}(\log n)^C) with (C>1/(1-d_r)).

Indeed an arc shorter than δ_r forbids an r-run of one carry sign. Binary strings avoiding a prescribed r-run grow at rate λ_r: divide at the occurrences of the opposite letter, with each new block having any length 1 through r, which gives the r-step Fibonacci recurrence (initial/final incomplete blocks only change a constant). Therefore the cover of allowed phases has O_r(Q'^d_r) intervals of length O(1/Q'), with (Q'\) the retained tower height, truncated to scale n² if necessary. The number of eligible prime denominators through n is at most

    O_r(Q'^d_r (1+n²/Q')).

For Q'≤n² this is O_r(n² Q'^(d_r−1)), which is o(n/log n) under either displayed growth condition. The fixed-cutoff prime number theorem then forces the exponent t_r by allowing the normalized prime threshold to approach it from below. For r=2 this gives exponent 17/31 already above tower-height power (1/(1-\log_4\varphi)≈1.532); for r=3 it gives 65/111 above power about 1.784. As r increases, the thresholds approach the quadratic scale and 3/5. These bounds are lower bounds for actual prime-grid phases, not just a count of continuum components.
