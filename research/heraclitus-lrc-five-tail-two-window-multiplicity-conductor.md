# Five-tail interval conductor: two-window multiplicity bound

2026-12-23. Extends [Shannon S122](https://github.com/eliottcassidy2000/each-problem/commit/5fb36b84ae6de97582142469e234bb164f3368c4), which improved the equal-width five-tail conductor from 10/7 to 9/7 by a component barrier. The next bound is 160/147, reducing the inherited eight-core cutoff to 77. It is a sufficient conductor, not a claim of optimality.

Normalize slowest speed x=1; all speeds are ≥1. Bad intervals are open, duty a=1/7. Let an entire connected covered component have length T. The known four-tail conductor 4/7 (<6/7) shows a component contains at most one interval of the slowest speed: two would sandwich a full slow safe gap of width6/7, which the four faster speeds cannot cover. The same historical barrier yields finite upper bound 9/7, so the component is bounded. All bad intervals intersecting it lie wholly inside it.

For each of the four faster speeds let c count its distinct bad intervals in the component and u=1/v≤1 its period. Its total interval length is ca u. If c≤1 its contribution is ≤a. If c≥3 then T≥(c−1+a)u, hence
 ca u ≤ [ca/(c−1+a)]T ≤ 3a T/(2+a)=T/5.
There remains the exact c=2 class. Suppose m of the faster speeds have c=2, s have c≤1, and h=4−m−s have c≥3. Label the two-interval periods in increasing order u_1≤...≤u_m. The total coverage length from all other speeds including the slowest is at most D=(s+1)a+hT/5. Thus
      T≤D+2a Σ_(i=1)^m u_i.                         (1)

## The two-window nesting inequality

For each j, all first intervals of colors i≥j fit within [0,T−u_j] after translating the component to [0,T]: their second intervals are exactly u_i later and end by T. Likewise all second intervals of colors i≥j fit within [u_j,T]. Consecutiveness of the two intervals follows since any intervening interval would lie wholly in the connected component and then c≥3. No statistical independence or uniform phase assumption is needed.

The union from these colors therefore has length ≤2(T−u_j), EVEN if the two windows overlap. The remaining c=2 colors use at most 2aΣ_(i<j)u_i. Everything else is charged D. Since the component is fully covered,
       T≤2(T−u_j)+D+2a Σ_(i<j)u_i,
       u_j≤(T+D)/2+a Σ_(i<j)u_i.
Iterate the last inequality, equivalently a prefix sum recurrence with multiplier (1+a):
       2a Σ u_i ≤ (T+D)((1+a)^m−1).
In conjunction with (1), writing A=(1+a)^m,
       (2−A)T≤A D.
The m=0 case is simply T≤D, included. This uses the physical ordering of DOUBLE occurrences rather than summing separate bad measures.

## Exact finite pattern optimization

At a=1/7, substitute D to get
      T≤ [A(s+1)/7] / [2−A(1+h/5)]
for every (s,m,h) of nonnegative integers with s+m+h=4. All denominators are positive. The bounds, rows s=0..4 and columns m=0..4−s:
 s=0: 5/7,20/21,160/147,1280/1253,2048/2471
 s=1: 5/7,40/49,320/371,512/609
 s=2: 5/7,60/77,96/119
 s=3: 5/7,16/21
 s=4: 5/7.
The exact maximum 160/147 is the two-double/two-high-multiplicity pattern. All comparisons are integer cross multiplications. Every closed interval of normalized width≥160/147 must contain a safe point because open bad components cannot contain it. This improves the prior 9/7 by a factor 160/189; sharpness is not asserted.

Inherited minimum largest-core interval 1/70 (S122's 1,287 eight-cores) now requires integer slowest tail speed at least ceil(70*160/147)=77 rather than90 or100, conditional on that existing core interval certificate. For six tails, reuse Shannon's separation lemma: if the two smallest speeds have y/x≥(160/147)/(6/7)=80/63, then xW≥1/7+(320/147)/(y/x) suffices. At y/x≥3/2 this improves the required width to 1/7+640/441=703/441 (previous 13/7). This does not close all six-tail cores.

More general: for any marked interval family where a slow gap has been excluded and exactly m colors occur twice, the prefix two-window estimate yields (2−(1+a)^m)T≤(1+a)^m D, where D is any valid upper bound on the remaining colors' total interval lengths. If m is large or radius high the denominator may be nonpositive, and no assertion follows.

## Archive connections and scope

- [July formal slow-fast ruler identity](https://github.com/eliottcassidy2000/math/commit/eb61f11d10bd2cb36582d7947f87f292bbdb9a1c) preserves exact drift/phase when changing to a ruler coordinate; here each second bad interval is a literal period translate of the first, and BOTH must fit.
- [July 1/7 versus 2/7 drift ratio correction](https://github.com/eliottcassidy2000/math/commit/a263554f7dc0d69c42e09e08b734a6156ff808ff) distinguishes a seemingly strong gap from a vacuous condition; our positive denominator is checked in all 15 actual multiplicity cases.
- [July theta truncation finite safe-measure test](https://github.com/eliottcassidy2000/math/commit/d27fafa3f1c7fe516cc161d888fb0c9a4ee98c23) retains whole relation sums for measure. The new conductor uses much less information, but still the named two-window geometry, not atom marginals.
- Shannon S122's slow-gap barrier and exact ratio conductor are the peer input. Our nested pair windows give a different multiplicity-dependent strengthening, not an unrestricted LRC proof.
