# Prime 31 lowers the global cap-eleven ceiling to 143, not 132

On the [old 151-transition incumbent](https://github.com/eliottcassidy2000/math/commit/5dd507bf9cd5b37a145315740b04ca21afe03d6d), prime 31 leaves only 132. Over **all** segments and phases the cap-eleven wheel through 31 instead has sharp vector
\[
 (143,23,13).
\]
The winner changes base segment. This is an unconditional upper bound for consecutive primes, not a prime-tuple occurrence.

## Exact global search and an independent witness

Start from the [through-29 scheme](https://github.com/eliottcassidy2000/math/commit/8cb47486848f53fa2409613e9e7e7f612dc0d632ac) and the old incumbent's verified lower value 132. Branch in order 19,23,29,31; after each phase split the surviving sites at gaps \(>11\), and compute the upper lane vector of each remaining segment. A cut at width \(>11\) cannot be repaired by later omissions. At a node, discard all descendants if its lane-zero score is at most the incumbent; also discard a child interval of physical width \(w\) if \(w-3\) cannot beat the incumbent. A run of \(L\) transitions has \(L+3\) steps, each at least one. All omission phases in the fixed coordinate remain independent choices by CRT, including after the segment is cut.

Lanes one and two need no new search: there are witnesses through 29 with \(23+4=27\) and \(13+4=17\) sites. Neither can cover 31, so each has a passing phase at 31. Their old upper bounds remain. The global scan made \(22,1247,6948,3585,1317\) segment DP calls at base,19,23,29,31 respectively; the lane-zero incumbent reached 143 in segment \([13081,14327]\) with omitted residues \((6,8,12,22)\). As an independent check, the simple last-two-gap replay on just this interval and phase gives \((143,13,8)\), so the lane-zero bound is attained **in the enlarged wheel**. The first \(D\)-pair at actual prime start 31 is \((0,0)\); the prior proof handles smaller starting primes, and for starts above 31 the wheel constraints are necessary.

[Standalone global replay](https://github.com/eliottcassidy2000/math/blob/0bfccf68b493c889cc7795a58c3681a28dc1bd30/research/gilbreath-cap-eleven-global-wheel-31-replay.js) verifies the maxima.

## Next cuts on the new incumbent only

| Added prime | Lane-zero maximum on the new incumbent | Maximizing omissions when that maximum is below 143 |
|---:|---:|:---|
| 37 | 140 | 7 |
| 41 | 140 | 10 |
| 43 | 140 | 7 |
| 47 | 142 | 13 |
| 53 | 143 | — |
| 59 | 143 | — |
| 61 | 143 | — |

This table tests only the new winning segment and its inherited four phases, in the same physical coordinates. It supplies a good lower seed 140 for the global 37, 41 or 43 replay, **not** a global upper bound past 31. The shift from the old local 132 guess to the actual global 143 is exactly why one must keep competing segments.

## Atlas transfers

- [Physical starts and marked grid lock](https://github.com/eliottcassidy2000/math/commit/d4f802fce6fa84191e75a085772203577752685c) keep phases in one coordinate frame when a shorter child segment is split off.
- [Mandatory coverage at equality](https://github.com/eliottcassidy2000/math/commit/a002004e161acf040918b01521e92b00f5f93efb) separates an upper bound from a viable equality configuration; the small independent replay certifies equality for the winning phase.
- [The two-cover deficit](https://github.com/eliottcassidy2000/math/commit/0b80b06763dbf1d264ac0badd81858f8aaece484) warns against dropping the common named object after a local cut. Even a large drop on one segment does not estimate the best of all other ones.
