# An unavoidable cost of unread appends in the fixed-charge Gilbreath strategy

[Hadamard's full shared-phase DAG](https://github.com/eliottcassidy2000/math/blob/77017aa582dca47af7cef555aad85a3c7c3ac27b/research/gilbreath-full-dyadic-burst-shared-parity-phase-dag.md) computes exact deadlines for the sufficient live-hit strategy. How far can that strategy improve just by coupling more phases? There is a baseline-independent lower bound: **every additional unread stage of charge B costs at least 2B positions in the worst history**, even with exact joint optimization.

At a fixed predecessor, the two extensions are complementary words and have the same start L. Let their live requirements be B0 and B1, and let D(n) be the number of ones minus the number of zeroes in the first n sites of the first extension. The worse of the two deadlines waits exactly until the first n satisfying

    n ≥ B0+B1 + |D(n)−(B0−B1)|.

This is just the simultaneous requirement that the first word has at least B0 ones and at least B1 zeroes. In particular n≥B0+B1. At each stage choose the later child of the history actually reached. For constant B this constructs **one legal history** with cumulative delay ≥2jB after j unread stages. There is no illicit selection of independent history phases. If a driver ends early, the sufficient strategy fails, which is consistent with the bound. The same argument allows varying charges by using the minimum sibling-charge sum over legal predecessors at each stage where both parities remain allowed.

Since the triangle gains only one right-diagonal site per append, an initial suffix of width W certified by this fixed-charge strategy cannot thereby survive more than floor(W/(2B−1)) further unread appends (starting after the last fully known stage). Exact phase coupling can remove fluctuation costs but cannot itself turn this particular strategy into indefinite renewal. A renewal proof needs additional rooted input, a richer gateway, or a restriction on the actual prime parity history; this is not an impossibility result for other strategies or for Gilbreath.

## Calibration on the 32,768 prime-gap checkpoint

Use the cited phase-DAG convention: stage 0 has a known parity word, and is not counted among the 16 unknown stages. From the reset at depth 14,899, read its first B hits, ending at E0. The floor after the next 16 stages is E0+32B. Replaying the source's rooted Pascal parity tape gives:

| Charge B | E0 | Unavoidable floor | Exact full-history deadline | Excess |
|---:|---:|---:|---:|---:|
| 63 | 15,026 | 17,042 | 17,211 | 169 |
| 127 | 15,132 | 19,196 | 19,471 | 275 |
| 255 | 15,388 | 23,548 | 23,893 | 345 |

The excess, not the full height budget, is the remaining room for improving that fixed-charge calculation by more information about the phase.
