# Adaptive probes save one read against an erasure or a wrong marked span slope

The [fixed-bank slope observer](https://github.com/eliottcassidy2000/math/blob/6a0dc5203b73d843f8b1794ca6f82c0faa4e1153/research/gilbreath-marked-span-slope-observer-banks.md) distinguishes eight entrances using at most one read per phase mod 15. Allow the next phase to depend on all earlier answers, retain the no-repeat condition, and count worst-case total probes including erasures. The exact budgets are:

| Wrong answers | Marked erasures | Adaptive | Fixed |
|--:|--:|--:|--:|
| 0 | 0 | 2 | 2 |
| 0 | 1 | 3 | 4 |
| 1 | 0 | 4 | 5 |
| 0 | 2 | 5 | 5 |
| 1 | 1 | 6 | 7 |
| 2 | 0 | 7 | 8 |
| 1 | 2 | 8 | 8 |

Every unit phase is an optimal first question for the clean, single-erasure, and single-lie cases. Nonunit phases are sometimes useful later. These are queries of stabilized wheel-optimal spans, not probes of actual prime occurrences.

## Certificate

A state consists of the remaining phases, erasure budget h, and disjoint masks A_i of entrances with exactly i wrong answers so far, for 0≤i≤e. The terminal condition is that their union contains at most one entrance. On asking phase p and seeing a reported slope with truth mask M, move to
`A'_i=(A_i∩M)∪(A_(i−1)\M)`, with A_(-1) empty. Record a marked erasure by subtracting one from h and keeping all masks. In either transition the phase is consumed. The impossible-response set is empty and need not be branched on. If a wrong reply uses a value outside the six legitimate slopes, it has empty truth mask and is equivalent to the empty-mask branch already examined.

For a remaining budget k, try each unused phase; it is winning exactly when every admissible successor is winning with budget k−1. The depth-zero and singleton rules give the exact finite minimax by induction. Constant phase 0 carries no information and is omitted (moving its possible adversarial response to the next informative query never improves a strategy that spends a probe there). The [replay](https://github.com/eliottcassidy2000/math/blob/3887128a68d7ee168d3178199ae2405a74f58204/research/gilbreath-marked-span-adaptive-slope-probes.js) evaluates the recurrence below and at each optimum, reporting the possible first phases as well. The resulting comparison distinguishes adaptable observation from the [scale-aware compression of a known entrance](https://github.com/eliottcassidy2000/math/blob/8c28ce2b4dbfee7aebc705c6ea36d059e968089f/research/gilbreath-marked-entrance-scale-aware-compression.md): this problem does not know the entrance, and chooses scale probes to recover it.
