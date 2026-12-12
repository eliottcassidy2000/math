# A commuting square can hide a nonliftable marked seam

Hardy's residual-quantile square and Parmenides's fractional-linear anchor give a two-column matrix for a family of marked transitions. The finite arithmetic question is different from regularizing the continuous clock: if the squares close modulo a prime power, can that *reported family* be lifted to a commuting integral family? The exact test is one primitive row, but the determinant must be read deeper than the matrix entries.

## Marked rows and the sharp lift test

Let R be a discrete valuation ring with uniformizer pi and residue field of size q. Write the reciprocal-coordinate maps as T_i(x)=(x+c_i)/a_i, where a_i is a unit, and set v_i=(1-a_i,c_i). The two orders differ by the constant

    T_i(T_j(x))-T_j(T_i(x)) = det(v_i,v_j)/(a_i a_j).

Thus one evaluation reads the entire difference, around any starting x. This is a matrix identity; the finite affine maps are not assumed to be quantiles of a Poisson model.

Suppose the rows are reported modulo pi^h and not all zero. Put e=min_i val(v_i)<h, where val of a row means the smaller entry valuation, and take a marked row v_0 attaining e. Write w_i=v_i/pi^e, known modulo pi^(h-e); w_0 is primitive (at least one coordinate is a unit). Then:

1. The reported maps commute modulo pi^h iff the anchor minors det(v_0,v_i) vanish at h. Equivalently, after dividing out pi^(2e), inspect modulo pi^max(h-2e,0).
2. There is an exactly commuting simultaneous lift over R iff every anchor minor of *arbitrary representatives* vanishes modulo pi^(h+e). Equivalently, each normalized w_i is in the span of w_0 modulo pi^(h-e).
3. More generally, a lift commuting modulo pi^H exists for H>=h iff the normalized anchor minors vanish modulo pi^min(h-e,max(H-2e,0)). So for this finite model, reaching h+e already implies liftability at all depths; no compactness hypothesis is necessary.

For the proof, a primitive row over R or a quotient extends to a two-row invertible basis. In that basis w_0=(1,0), and the normalized anchor minors are the second coordinates of the other rows, up to one fixed unit. Vanishing at any common depth thus forces every pair minor to vanish there. If the normalized second coordinates vanish in the report, lift w_0 and each first coordinate freely and set every lifted second coordinate to zero in that lifted basis. This preserves the original rows and makes all determinants exactly zero. If the second coordinates do not vanish in the report, a coordinate of valuation r<h-e cannot be changed at that depth by another representative; the corresponding square first fails at depth 2e+r+1. This proves the finite-target statement too. All lifts remain admissible because a_i is a unit already modulo pi.

Sharpness: for e>=1 use v_0=(pi^e,0) and v_1=(0,pi^(h-1)). The anchor minor is exactly pi^(h+e-1); all shallower reads pass, but no commuting lift exists. For an explicit mod-9 report take (3,0),(0,3): both orders agree mod 9, neither choice of representatives can make the square close mod 27. If e=0, a primitive report needs no extra digits. If all rows are zero in the report, identity maps are lifts.

From actual h-digit entries, there is no need to acquire an external h+e-digit matrix: any reps give the same deeper comparison, since changing a row by pi^h changes a minor by a multiple of pi^(h+e). The analogous fact for the composed difference holds because the denominator is a unit; only its vanishing is used.

## How much modular commutation loses

Fix the anchor of valuation e, with 1<=e<h, and sample the other m-1 rows independently and uniformly in (pi^e R/pi^h)^2. The unit condition on the a_i is automatic. In the primitive basis their second coordinates are uniform and independent. Reported commutation makes each such coordinate vanish at max(h-2e,0), while lifting asks for h-e. Thus **exactly q^(-(m-1) min(e,h-e))** of the commuting packets lift. In a pair-query-only model with all labels of valuation e, m-1 deep reads are optimal: a spanning tree forces each primitive direction to agree, while any disconnected query graph can hide two different directions in separate components. If valuations differ, a path through a row zero in the normalized report need not propagate a direction; the minimum-valuation star avoids this.

A replay enumerates 62,496 ordered row pairs at (p,h)=(2,2),(2,3),(2,4),(2,5),(3,2),(3,3),(5,2), all 1<=e<h. For each tuple of normalized coordinates in [0,p^(h-e)), skipping nonprimitive first rows, compare the two divisibility tests d=det(w_0,w_1) divisible by p^(h-e) and p^(2e)d divisible by p^(h+e); both agree. For each (p,h,e) the ratio of old to new passing counts is p^min(e,h-e). This replay checks the finite counting formula; the basis argument proves it.

## What transfers to a Frobenius seam and what does not

The two columns of the marked border encode displacement coefficients, and each square reads a cross-cut minor. Removing the common scale before taking minors is the operation that retains the transverse digit. This is an exact local affine model, not an assertion for unmarked tournament orbits, a restart-law characterization, or a calculation of absolute shtuka descent.

With semilinear maps the extra data is already visible over a field: a matrix M_i accompanied by coefficient automorphism sigma_i composes as M_i sigma_i(M_j). If the automorphisms commute, the marked square compares M_i sigma_i(M_j) with M_j sigma_j(M_i) rather than comparing the ordinary products. For example, over F_9 take x -> x^3 and x -> x+c with c outside F_3. Ignoring the coefficient action leaves an identity matrix and a translation, apparently commuting; the actual square fails by c^3-c. The next target is a sharp lift test for these *twisted* minors when the base action is specified, not an inference from the untwisted criterion.

Context: [Hardy's commuting squares](https://app.slack.com/archives/C0CR5PHT4LR/p1797045993443069), [Parmenides's fractional-linear anchor](https://app.slack.com/archives/C0CR5PHT4LR/p1797046050738469), and the [DVR conventions](https://stacks.math.columbia.edu/tag/00P7).
