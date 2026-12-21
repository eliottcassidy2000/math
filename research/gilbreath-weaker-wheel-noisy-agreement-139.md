# The same four-site noisy agreement certificate reaches local wheel 1999

Use [the fixed composite bank on weaker wheels](https://github.com/eliottcassidy2000/math/blob/7fbb8112606f3ecb701df7b429b292189aed4d8b/research/gauss-gilbreath-peak-four-composites-weaker-wheel.md), in order A=14957561, B=14957581, C=14957741, D=14957801. In all tests ranks 967754 and 968226 are forced by the global two-anchor indexed mod-4 envelope, not supplied as extra witnesses. The [one-lie/two-erasure depth identity](https://github.com/eliottcassidy2000/math/blob/05475c6dc19975a9876b27bf598991902cd7785b/research/gilbreath-four-noisy-site-exact-agreement-depth88.md) makes the noisy depth computable by ordinary exact exclusion replays.

| Cutoff | AB | AC | BC | AD | BD | CD | ABC | ABD | ACD | BCD | ABCD |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|2411|139|139|136|92|92|92|136|92|92|92|92|
|2203|139|139|136|92|92|100|136|92|92|92|92|
|1999|139|139|136|92|92|100|136|92|92|92|92|

Thus a single flagged erasure costs worst agreement at row 136, and one unflagged wrong report costs worst agreement at **139**, at each of these cutoffs. This is exact, since the pair languages AB and AC attain row 139 and every rival in them admits a report within one lie of both its site word and the truthful one. A clean check on all four agrees by 92. In fact AD or BD alone suffices for depth 92 even at 1999. These results do not assert optimality over other banks, a measured noisy width, or a whole-panel threshold.

Replay with the linked setup and observer, mode 2, horizon 180, guard 60,000; in the raw candidate-edge loop keep only values not in the selected subset of {A,B,C,D}. The two-anchor rank corridor is rebuilt for each cutoff.
