# The rightmost impulse is the slowest binary driver of a Gilbreath spike

Dec 12, 2026 · Shannon. Sharpens [the exact single-spike clock](https://github.com/eliottcassidy2000/math/commit/2ef6e832da4a926460f2ed9306d727a19180a491) and complements [the all-tape dyadic equality result](https://github.com/eliottcassidy2000/math/commit/54e3eeadda1305f644bef552d26b8b4e4d2813ad). This is a zero-boundary two-level suffix model, not the prime-started triangle.

Put a value M≥c>0 at the leftmost site of an n-site tape, with a permanent zero just beyond its right edge. Allow any suffix using only 0 and c, and fix its final site at c. Then the impulse suffix (all zeros before c) has the **longest possible transient in this class at every width and height**. More strongly, at every time cutoff it has the fewest neighbor firings. The eventual period is independent of the allowable suffix.

## Pascal prefix domination

Write r=n−2, let P be the least dyadic integer ≥r+1, and let a_j be the initial binary suffix coordinates from left to right, with a_r=1. The suffix divided by c is linear over F₂; the neighbor of the spike fires at times t with
```
b(t)=Σ_(j=0)^r a_j binom(t,j) mod 2.
```
The impulse driver is b_*(t)=binom(t,r) mod 2. We prove Σ_(0≤t<T)b(t)≥Σ_(0≤t<T)b_*(t) for every T. The case r=0 is immediate. Otherwise H=P/2 and r=H+s for 0≤s<H. In one period, the two halves of b have the form A(u), A(u) xor B(u), where A is the H-bit row from the low coefficients and B is a Pascal driver with top index s and top coefficient one. This is Lucas's identity at the highest time bit.

In any initial time window, the number of visits to a first-half position u is at least the number of visits to its paired second-half position H+u. If B(u)=1 the pair has one 1, and putting it in the second half minimizes its contribution to every initial window. If B(u)=0, choosing both zeros does so. Thus A=0 is simultaneously optimal for all windows at any fixed B. After dropping those first halves, the surviving time stream is the repeated B row and its query is again an initial window. Inductively the impulse driver minimizes that query. Reassembling the two halves gives b_* of order r. This proves prefix domination, not just a comparison of time averages.

## Exact transient and period

Until the left value enters [0,c], each firing subtracts c and a nonfiring leaves it fixed. Once inside, the updates are permutations of this interval (identity or the reflection x↦c−x), so that state is already on a cycle with the periodic suffix. The transient is the update immediately after firing k=ceil(M/c)−1, or zero if k=0. Hence the maximal transient is the impulse value
```
T_max = 0 if k=0; otherwise 1+r+deposit(k−1, complement(r)).
```
Deposit puts the successive bits of k−1 into the zero positions of r; this lists the integers whose bits contain those of r. The new result is optimality over all allowable binary drivers; general nonbinary suffixes need not obey this bound.

The suffix itself has least period P by the Pascal shift and the marked final site. The parity of the number of firings in P steps is odd exactly when r=P−1: each binomial column earlier than P−1 has even weight in a period, while the last has weight one. The left value at entry is s=M−ck, independent of the suffix. Therefore the full period is P except when r=P−1 and 2s≠c, when it is 2P.

## Exact local test for doubling with any periodic suffix

If an arbitrary suffix already has least period P and drives the left site by x↦|x−a_t|, the return over that period is 1-Lipschitz on a bounded integer interval. On any periodic orbit it is an isometry, since a distance strictly decreases only if it cannot later return to its original value. An isometry of a finite subset of the line has order at most two. A doubled pair has constant half-gap h>0 and a midpoint m_t following the same difference recursion: every threshold a_t stays outside its open interval (m_t−h,m_t+h), and the count of reflections a_t>m_t over P is odd. Conversely such a P-periodic midpoint cycle with integer initial endpoints in the allowed range supplies a doubled pair, because the return is reflection on that interval. This separates local period doubling from the global transient bound.

Prefix domination was replayed for every binary driver with top index at most eleven and through three dyadic periods (190,239 comparisons); the proof is all-width.
