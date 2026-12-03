# A singleton handoff at 5990 and the centered-pair relay

Continue [the precise 5988 edit](../5988_recentered_unit_score_transport_20261203/README.md).
Use Theta(x)=(x^3-x)/6, with x one higher than the ordinary
tetrahedral index. A diagram here has exactly five positive
rows. A move keeps a singleton, preserves the center of one
pair, and actually changes the center of the other pair.

## The handoff

| Height | Theta-indices | Ordinary row lengths |
|---:|---|---|
| 5988 | 8,16,18,20,26 | 84,680,969,1330,2925 |
| 5989 | 13,14,20,21,24 | 364,455,1330,1540,2300 |
| 5990 | 6,15,19,20,26 | 35,560,1140,1330,2925 |
| 5991 | 5,13,15,22,27 | 20,364,560,1771,3276 |

- 5989 -> 5990: keep Theta(20)=1330. The pairs
  (13,21)->(15,19) keep center 17, and
  (14,24)->(6,26) move center 19 -> 16.
- 5990 -> 5991: keep Theta(15)=560. The pair (6,26)
  from the first move now becomes the stationary pair:
  (6,26)->(5,27) keeps center 16. The other pair
  (19,20)->(13,22) moves center 19.5 -> 17.5.
  This drops the old singleton 1330. In both moves,
  no other row occurrence survives.

This route regroups at 5989. From the exact prior 5988
edit, the pair (14,24) arrived as the moving pair. I checked
that it cannot serve immediately as the stationary pair in
a 5989 -> 5990 extension with this relay and either a genuine
singleton handoff or the same singleton with all four other
rows changing. The path displayed above does not assert that
stronger compatibility at 5989.

## Exact two-register selector and finite continuation

Index each target diagram by labels (s,M), where s is its
singleton index and M the sum of the stationary pair's indices
(twice its center). The records also retain the actual pair
and the two remaining indices. In an incoming state preserve
the diagram, previous singleton, and last recentered pair.
At the next move pick a new singleton, use the previous
recentered pair as the old stationary pair, and look up the
same (s,M) at the target height. Require the remaining
pair's sum to change. Multiplicities are respected: remove an
occurrence of the singleton, then choose disjoint pair occurrences.

With every handoff changing singleton and every move replacing
all four other rows, initialized with the exact 5989 diagram
and singleton 20 on 5989 -> 5990, exhaustive reachability gives

    height   5990 5991 5992 5993 5994 5995 5996 5997
    states      6    4    1    1    2    5    5    4
    height   5998 5999 6000 6001 6002 6003 6004
    states      4    6    4    8    1    1    0

A state includes the row list, preceding singleton, and
arrived pair (the only data needed for the future).
The checker can reconstruct a single path. If other rows
may also survive, but the singleton still changes and the
last pair still relays, a path exists to every prescribed
height along the interval through 6200 (151 terminal states).
The 6004 obstruction is only for the stronger move model,
not for five-term existence or every way to edit the rows.

The same register can be implemented purely arithmetically.
For a pair sum M and difference D,
pair area = (M^3-4M+3MD^2)/24, with D congruent to M mod 2.
Subtract the candidate singleton and the pair contribution
from the target; the remaining pair must hit the residual
exactly. The center sum is load-bearing, not a statistic
one can infer from a short color tag.

## What A/B/C cannot predict

Use the prior [canonical diagonal](../ferrers_zeckendorf_stripe_lanes_20261203/README.md)
and take a row's color at its length Theta(x), not at x.
Consider a different legitimate 5990 diagram
(16,17,19,20,23), reached from the given 5989 diagram
keeping 20. Now try to hand off to singleton 19 (length
1140). Its two source pairs are (16,20) and (17,23);
the full ordered color signature is C;AB;AB. Two target
proposals at 5991, each sharing just the single old row,
have the identical signature C;CA;CC:

- (6,6,12,19,30), with pairs (6,30),(6,12), works:
  fixed pair sum 36, moving sum 40 -> 18.
- (2,7,19,19,28), with pairs (19,28),(2,7), fails:
  even re-pairing the four non-singleton occurrences gives
  possible pair sums 9,21,26,30,35,47, disjoint from
  the source's 33,36,37,39,40,43.

In particular the color word alone does not decide local
compatibility, even when it sees the same actual source,
the same singleton, the same two heights, and the same
four-replacement budget. It may rank candidates; the exact
(s,M) join is what certifies a move. The natural next
question is how often the exact register survives at
arbitrary heights, not whether three colors themselves
imply a global Pollock successor law.

Replay: node check.js.
