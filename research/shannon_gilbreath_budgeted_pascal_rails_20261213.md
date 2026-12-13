# The near-ceiling Gilbreath inverse lives on marked Pascal rails

Input: a binary wall word (or arbitrary nonnegative wall word) through time n. Recover column j by reversing the marked two-parent gate: choose A+B or the legal A-B. Let B_j(i) denote the all-addition array. As in [the first-toll identity](https://github.com/eliottcassidy2000/math/commit/a485bd3330807df4fc9d35677b91022bba0829df), a positive subtraction at (j,i), with actual right-parent height q, costs q*C(n-j,i) in units of half the deficit below B_n(0).

## Truncation and precise geometry

Fix integer half-budget D>=1. In every cone whose endpoint is at least B_n(0)-2D, all positive subtractions lie in the marked set C(n-j,i)<=D and there are at most D of them. The site restriction is sharp uniformly over binary wall words: at j>=2 choose a single pulse at time i+1. On its pure addition cone the two parents at (j,i) are j-1 and 1, so a lone change spends exactly C(n-j,i). At j=1 use b_i=b_(i+1)=1. No other toll is needed.

There are two complete rim rails, with 2n-1 sites in all. In the remaining part, the rail at distance h from each rim begins at layer ell=n-j=2h and ends at the largest layer with C(ell,h)<=D (truncate at ell=n-1). Count a shared central site only once. In particular no interior site is eligible beyond layer D. If n>=D+1 and D tends to infinity, the number of eligible sites is

    2n-1 + 2D + 2 sqrt(2D) + O(D^(1/3) log(2D)).

Indeed h=1 ends at D, h=2 at (1+sqrt(1+8D))/2 rounded down, and for h>=3, C(ell,h)>=C(ell,3) so ell=O(D^(1/3)). Also C(ell,h)>=C(2h,h)>=2^h, so only O(log(2D)) such distances occur. For each fixed number s of rails the omitted band bound is similarly O_s(D^(1/(s+1)) log(2D)), once s+1<=ell/2; the exact counting rule avoids this asymptotic.

## Exact verification using marked comparisons only

List proposed positive toll sites in increasing j. To recover an actual parent at column v and time x, subtract from B_v(x)

    2 sum_{(j,i) already marked, j<=v} C(v-j,i-x) q(j,i),

using zero for binomial coefficients outside the usual range. This gives the parent values without reconstructing unmarked cells. At each mark check A>=q>0, add q*C(n-j,i) to the budget, and accept the desired endpoint exactly when the final total equals its half-deficit. Elsewhere use additions. This is both necessary and sufficient for compatibility with the *specified* word, with O(D^2) arithmetic operations after the requisite pure values and binomial coefficients are available. For example, searching all subsets of at most D eligible sites is an exact near-ceiling feasibility algorithm. At fixed D, the candidate site count grows linearly with width rather than quadratically; this is not a polynomial-time claim uniform in D. Additional integer observations can be checked by the same formula.

Replayed the exact endpoint sets within half-budget 3 for all 508 binary wall words of lengths 2 through 8, and the sharp single-site constructions for all 2,925 sites through width 25. This is a compatibility theorem on inverse difference cones, not a demonstrated bound on the actual prime tape.
