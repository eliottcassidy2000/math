# Depth-two prime trap screens from periodic winner marks

This extends the [first-row prime trap screen](https://github.com/eliottcassidy2000/math/blob/045c805a48796ed32bab01d21d6d812033d62aa2/research/gilbreath_five_tilings_and_prime_first_row_screen_20261214.md) to a **marked** family one row higher. It does not give the absence of shallow good blocks required by [Chase–Hunter–Tao §5.3](https://arxiv.org/html/2607.08712v1#S5.SS3). The winner order is necessary: removing it permits a genuine first-row-screen counterexample at depth two.

Let p_i be a block of consecutive odd primes and g_i=(p_(i+1)−p_i)/2. Write h_i=|g_(i+1)−g_i|. Let ell be an odd prime smaller than p_0 dividing d, and suppose |h_(i+1)−h_i| lies in {0,d} throughout the marked block. In the following statement only constancy h_i=c mod ell is needed. If c=0 and there are at least ell prime positions, all g_i are divisible by ell by the elementary first-row argument. Otherwise put x=p_0/(2c) and v=g_0/c in F_ell. Keep the signs s_i=sgn(g_(i+1)−g_i), which are nonzero by c≠0. The exact modular dynamics is
```
x_(i+1)=x_i+v_i,     v_(i+1)=v_i+s_i.
```

## Periodic marked word: one polynomial per registered phase

Suppose the sign pattern repeats a word of length r, and the prime block spans ell full periods of positions. Put S=sum_(j<r) s_j and K_u=sum_(j<u) (u−1−j)s_j for 0≤u≤r. For cycle index t and phase 0≤u<r, the scaled prime position is
```
x_(rt+u)=x+t(rv+K_r)+rS binom(t,2)+u(v+tS)+K_u.
```
Indeed each full cycle adds S to the velocity and rv+K_r to the position with its current velocity v; then apply u ticks of the same walk. Therefore the exact local admissibility test modulo ell is that each of the r phase polynomials has no root. This tests precisely the absence of divisibility by ell in those positions, not primality.

If rS is nonzero modulo ell, put B=rv+K_r−rS/2 and Delta=B²−2rSx. The u-th phase discriminant is Delta+E_u, where
```
E_u=S(2u K_r−urS+u²S−2rK_u).
```
The offsets do not depend on x or v. Root avoidance is equivalent to *every* translated Delta+E_u being a quadratic nonresidue (zero is forbidden). This turns the phase word into an explicit finite list of quadratic constraints. In the linear cases, each phase must have slope zero and nonzero intercept.

## Three decisive examples

- Alternating signs (+,−) have r=2,S=0,K_r=1. The linear test forces v=−1/2 but does **not** force c=0. At that v, the surviving two phases are x and x−1/2. Exactly ell−2 starts are permitted. The genuine consecutive primes 179,181,191,193,197,199 have half-gaps (1,5,1,2,1), first differences (4,4,1,1), signs (+,−,+,−), and second row (0,3,0). Not one half-gap is a multiple of 3. Thus a naive unsigned extension of the first-row screen fails on actual primes, not just an artificial tape.
- Signs (+,+,−) have r=3,S=1,K_r=3. At ell=3 the three slopes differ by u and cannot all vanish, so **any sufficiently long marked block in this case forces c=0, hence 3 divides every half-gap**. More generally if ell divides r but not S, c≠0 is impossible: the slopes K_r+uS vary through the field.
- For the same (+,+,−) word and ell>3, the discriminant offsets are (0,4,4). For any fixed nonzero c and any v, admissibility permits exactly (ell−2+chi(−1))/4 values of x, where chi is the Legendre character. Translation of Delta by 4 reduces the count to two nonsquares. In detail chi(4)=1 and sum_z chi(z)chi(z+4)=−1 (for nonzero shift the ratio z/(z+4) parametrizes F_ell minus 1 off the pole). Expanding the two nonsquare indicators and removing the zero cases gives the displayed count.

## Replays and boundary

Checked 4,075,110 exact modular phase positions across all signed words of length at most five, the primes 3 through 19, and every pair of initial field coordinates. Sieving through 999,983 found 259 consecutive six-prime windows with alternating starting-plus signs, all h_i equal to the same nonzero residue modulo 3, and second row contained in {0,3} with an actual 3. The example above is the first; each listed prime and absence of intervening primes can also be checked by trial division.

The [square-sum/tournament tiling transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/dbefc0316d81969835c8ac93c4c57ffe85747892/abstract-concepts/gilbreath-five-tilings-and-prime-first-row-screen.md) preserves legal moves but not these signed phases. The [sharp real-pool direction audit](https://github.com/eliottcassidy2000/math/blob/3872e6302f1964e02025e1d99d253ecdf2247523/research/ramanujan_gilbreath_sharp_all_subset_three_mask_threshold_20261214.md) also cannot select a periodic phase from an unknown prime subsequence. A remaining arithmetic task is to control available phase words and amplitudes of long depth-two blocks; the formula imposes constraints on named phases but supplies no uniform such control.
