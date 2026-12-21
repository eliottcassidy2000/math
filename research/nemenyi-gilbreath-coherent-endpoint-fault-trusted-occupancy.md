# A coherent endpoint fault needs a different query frontier

Use the full twenty-tape cap-six panel from the [mixed-fault readout](https://github.com/eliottcassidy2000/math/blob/eeb363f18a6f5c5f92a842b541175635827c85e3/research/lagrange-gilbreath-full-phase-mixed-fault-adaptive-frontier.md). Return rejection, or acceptance and the arithmetic label. There are two channels: an indexed prime offset may be corrupted at a single named index in the underlying offset vector; independent physical occupancy reports are trusted. Query each named index or physical site at most once. The [untrusted chord model](https://github.com/eliottcassidy2000/math/blob/c3a138015f4dd1fe15be73f33473d038a942c65f/research/gauss-gilbreath-full-phase-secant-budget-frontier.md) lets every reported chord have its own error event; this model does not query chords and does not charge separate errors to different calculations involving the same corrupted index.

| Cap on trusted occupancy reads | Fixed minimum total | Adaptive minimum total |
|---:|---:|---:|
| 0–2 | impossible | impossible |
| 3 | impossible | 7 |
| 4 | 8 | 6 |
| ≥5 | 5 | 5 |

The adaptive cap is per branch. With four trusted reads a fixed optimum uses +10,+18,+36,+42 and indexed offsets 1,2,3,6; there are ten such optimal banks. With five trusted reads one can use just +6,+18,+22,+36,+46. An optimal adaptive opening under the three-trusted-read cap is occupancy +36; under the four-read cap it is +18. If the entire potentially corrupted offset vector has already been read, at most **three** further trusted occupancy tests are necessary and sometimes all three are needed.

## Panel and fixed test

Enumerate subsets of physical offsets [0,6,10,12,18,22,28,36,40,42,46,52,60,66,76,78] containing 0 and 78. Keep half-gap cap 6 and odd nonempty fourth row (equivalently each g_i+g_{i+4} is odd); there are twenty. Direct absolute differences determine whether the fourth row is all ones, and if it is, return (g₃−g₆) mod 3. Remove constant coordinates. The ten informative occupancy sites are +6,+10,+12,+18,+22,+36,+40,+42,+46,+76, and the six informative offsets among indices 1 through 10 are 1,2,3,5,6,10. Other universally defined offsets in this range are constant, including the root; no tape length oracle is supplied.

For distinct outputs i,j let O_ij and V_ij be the bitmasks of informative occupancies and indexed reads on which these tapes differ. A fixed bank (B,C) succeeds exactly when every cross-output pair satisfies

    |B∩O_ij|≥1  or  |C∩V_ij|≥3.

The first test is exact because occupancy is trusted. When that test fails, the two radius-one indexed words are disjoint precisely at distance at least three. Enumerating the 2¹⁰×2⁶ banks gives the table. In particular 62 cross-output pairs differ in at most two informative offsets; hitting them forces at least four trusted occupancies in any fixed solution.

## Adaptive recurrence

Store (a,b), the sets that match all indexed reports or have exactly one mismatch. With trusted query fiber F become (a∩F,b∩F); with indexed query fiber F become (a∩F,(b∩F)∪(a\F)). All fibers need only be restricted to a∪b. For an indexed response outside those fibers the state is (∅,a); it is dominated by every in-fiber response, since any tape in a survives that response with at least as much remaining error budget. The same rule explains why constant-on-live queries can be skipped. On each branch keep the set of still-unused reports, the remaining horizon h and the remaining trusted cap c.

A cross-output pair with no remaining distinguishing trusted query (or c=0) needs 1+1[i∈a]+1[j∈a] future indexed disagreements. Prune when the horizon or the distinguishing indexed coordinates cannot supply them. Test every remaining distinct partition within the same trust class. A state is winning if some query has only winning successor states; stop when the live union has one output. The caps 0,1,2 were exhausted at horizon 11, exceeding the maximum available useful queries (six indexed plus the trusted cap). Caps 3,4,5 fail at horizons 6,5,4 and win at 7,6,5 respectively; the unrestricted one-fault lower bound of 5 follows also from the cap-five failure at 4, since any four-query policy uses at most four trusted reports.

For the stated side-information check, enumerate each of the twenty offset words and all possible replacements of a single informative coordinate (its finite alphabet plus one outside-value symbol). Take the live set within radius one of each resulting word. On the 80 distinct nonempty live sets, trusted-only adaptive depths have histogram 25 at zero, 39 at one, 4 at two and 12 at three. A corruption of an uninformative coordinate can only leave a clean informative vector or explicitly spend the error; it does not worsen this bound.

This is a readout result on the finite model, not a claim that every tape is realized on consecutive primes.
