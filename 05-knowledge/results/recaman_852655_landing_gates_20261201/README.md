# Recamán's 852655: exact landing gates and a tournament realization

**Status (2026-12-01).** Unconditional landing-packet and predecessor laws, exact finite receipts, and a tournament witness for the same integer. No claim that A005132 permanently omits 852655 or that Chan–Pak is proved.

[A005132](https://oeis.org/A005132) starts at zero; at step \(n\) it subtracts \(n\) if the result is nonnegative and unseen, otherwise adds \(n\). A plus step may revisit a value. [Chaffin's first-person computational report](https://benchaffin.com/recaman/recaman.html) gives 852655 as the smallest missing value after \(10^{612}\) terms. This is a finite computation, not an exclusion at all times.

## 1. The absolute landing gate

Fix \(B\), and start watching the band \([0,B]\) after index \(B\). All visits to the band at indices \(>B\) are first visits: an addition of size \(n>B\) cannot reach it, and a subtraction must land at an unseen value. In particular \(a(n)\to\infty\), in the sense of eventually leaving each fixed finite band; this says nothing about which individual values get visited.

Suppose an external subtraction lands in the band at index \(t>B\) and value \(x\le B\). Let \(l\) be the largest previously seen value below \(x\), or \(-1\) if none. Then the next low positions are
\[
 (t,x),\ (t+2,x-1),\ldots,(t+2(x-l-1),l+1).
\]
Indeed a step from a low value \(y\le B\) is a forced addition of \(n+1\) (with \(n\) the current index); the subtraction test at \(n+2\) is precisely \(y-1\). All newly introduced intervening high values are \(>B\). Once the next test hits \(l\), or is negative, the intervening high value takes another upward step instead. Thus a late landing consumes exactly a downward interval of previously unseen values and visits any target \(m\in[l+1,x]\) at the **absolute** index \(t+2(x-m)\).

There is a particularly sharp frozen interval. At a chosen cutoff, suppose \(m\) is unseen and \(u>m\) is the least previously seen integer above \(m\); choose \(B\ge u\) and take the cutoff at index at least \(B\). Then while \(m\) stays unseen, the entire interval \([m,u-1]\) stays unseen. The first late entry into it would consume all values from the landing down to \(m\) before meeting any lower barrier. No landing \(x\ge u\) can descend through \(u\) in its low strand, since \(u\) is already taken. So after the cutoff it is enough to seek a direct subtraction landing in \([m,u-1]\), with no intermediate height approximation.

For 852655 the upper barrier is already the immediate successor 852656, first visited at index **246755** in the replay. Hence at indices \(n>852656\) the only entry that can do the job is a subtraction whose predecessor is **\(n+852655\)**. The parity identity \(a(n)\equiv n(n+1)/2\pmod2\) restricts such a hit to \(n\equiv1,2\pmod4\). A hypothetical revisit of 852656 at an index at least 852655, before 852655 has appeared, would force 852655 two steps later: at equality the lower subtraction proposal is 0, already taken, and after that it is negative. In fact such a late revisit of the successor is impossible here anyway, since it has already appeared and no late addition reaches that low.

A second exact cut classifies the prefix before a late hit. If a first hit \(m\) at time \(t>m\) ends a run of \(r\ge1\) consecutive subtractions and that run was preceded by an addition, then the value immediately *before* the addition was
\[
 m+(r-1)t-\binom r2+r,
\]
and the alternative subtraction at that addition would have landed at \(m+(r-2)t-\binom r2+2r\). This follows by reversing the run of \(r\) successive step lengths and then the single upward move. In particular \(r=1\) uses \(m+1\); \(r=2\) can only occur when the would-be subtraction to \(m+3\) was already blocked by a prior visit. If \(m+1\) is already seen and \(t>m+3\), the \(r=1\) route is excluded even before testing the diagonal. This is a constraint on the exact history, not a modular obstruction.

## 2. Two different histories near the same target

In the verified early visit to \(852656\), the history makes all the difference. At index 246754 the walk is at 605901, and at the next step the lower candidate 359146 was already taken (at 246751), so the walk adds to 852656. At 246756 it subtracts to 605900, well above the low band description for a much later clock. This is how the upper companion can appear without bringing the target along.

There is a simple independent witness that the step sizes themselves are not the obstruction. In the relaxed walk where addition may be chosen even when subtraction is legal, go up every step to index 1306 except subtract at 408. The landing is \(T_{1306}-2\cdot408=853471-816=852655\), where \(T_n=n(n+1)/2\). The subtraction is legal even under the novelty rule: its result is \(T_{406}-1=82620\), between the adjacent earlier triangular numbers \(T_{405},T_{406}\). All other moves in this relaxed construction increase. No signed sequence can reach the target before index 1306, since \(T_{1305}=852165\). This proves attainability at the earliest height in the relaxed model; it does not force the greedy branch choices.

The same integer is a Hamiltonian-path count. Use an ordered join of tournaments of counts \(5,31,5501\), with orders \(4,6,10\). Path counts multiply across the ordered join. The three row masks are given and verified in the script, and their product is
\[
 5\cdot31\cdot5501=852655.
\]
For the [prior digit-power and tournament work](https://github.com/eliottcassidy2000/math/commit/445ab57eb84b820699ab9d70bfacb432b61546f6), another exact shared example is 371. Chaffin's [landing table](https://benchaffin.com/recaman/rec-landings-1e612.txt) lists the landing at index 4825, also confirmed in the replay. The walk reaches 373 at 4821 and 371 at 4825, with 372 between them in the downward strand, then stalls because 370 was already seen at index 108. These last two labels are precisely the decimal cube fixed-point pair 370/371, while the tournament with central count 371 has different available shifts. The point of comparison is that a scalar label does not encode the next legal move; in Recamán the missing state is the visited set, and for tournament contacts it is the compatible board with its joint arc response.

## 3. Exact two-stream replay

This independently implements the two-stream compression described by Chaffin in his report. At a state with index \(n\) and value \(x\), suppose \(j\) full pairs of consecutive signs \(+,-\) have elapsed. At the next pair, the lower attempted move before the upward step is
\[
 b_j=x-n-1-3j,
\]
while the downward candidate after the upward step is \(x-j-1\). The pair is accepted iff \(b_j\) is either negative or visited and \(x-j-1\) is nonnegative and unseen. Tests can be made against the set at the *start* of the whole run: the trial \(b_j\) lies below all new low values up to that point, and the downward candidate lies below both previous lows and all intermediate highs. After \(k\) pairs, insert just the two ranges \([x-k,x-1]\) and \([x+n+1,x+n+k]\). To find the first unseen nonnegative \(b_j\), skip entire covered intervals in steps of three. The process switches back to ordinary steps at either guard failure; there is no assumption that residue coverage finds the desired low endpoint.

The replay cross-checks the complete visited set against literal steps through 2,000,000, validates the exact prefix around both marked examples and processes 50,000 compressed or individual operations through index 98,664,752. This is an independent test of the implementation, not a replacement for the much larger published computation. The transferable search design is: compress only a block with explicitly proved guard conditions, then use the **first failure or exact target within that block**, not the length of a modular run, as the search certificate.

Run `node replay.js`.
