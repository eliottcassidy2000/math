# A binary wall can retire a Gilbreath strip without being constant

Use fixed spatial columns, numbered 1,…,d from right to left. Let the exterior right wall be b(t)∈{0,1} and let x_k(t+1)=|x_k(t)−x_(k−1)(t)|, where x_0=b. All initial heights are integers in [0,M], M≥2. This generalizes the constant-one scenario in [the corridor discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797197226803219?thread_ts=1797196945.104729). The quadratic-width bound below is not a claimed improvement for the already sharper constant wall.

**Retirement.** If b has infinitely many ones, the entire strip becomes binary after finite time. If its zero runs have length ≤R, a uniform upper bound on the binary-entry time is
```
(M−1) [d(R+1)+d(d−1)/2].
```
In fact, when columns 1,…,k−1 have become binary, wait only for the next M−1 ones at column k−1 (or x_k−1 if the height of column k is known). Until the height reaches one, a one on the right decreases it by one, and a zero merely delays the process. Afterwards binary closure makes this irreversible.

For the supply of ones, work on a time tail on which columns 0,…,j are binary. Over F2, Δx_j=x_(j−1), where Δ is forward time difference (plus in characteristic two). Thus Δ^j x_j=b on that tail. If x_j stayed zero forever, so would b. Any L consecutive zeros in x_j give at least L−j consecutive zeros in b, proving a zero-run bound R+j. This holds only after the intervening columns are binary, exactly when the next column uses it. Sum the waiting times for j=0,…,d−1.

The R+j zero-run transfer itself is sharp for a binary strip: prescribe b=1 outside a run of R zeros, take the first j symbols of x_j on that run to be zero, and solve Δ^j x_j=b successively. Then x_j has exactly R+j initial zeros there; define intermediate columns by its time differences. For arbitrary launch times and M≥2, infinitely many ones in b are necessary for retirement of all allowed strips: launch the rightmost height at M after the final one and it stays M.

**Exact retained state.** With a shared retiring wall, two integer strips have identical entire future rows once both are binary if and only if their initial parity vectors agree. Their parity difference advances at every step, even before retirement, by I+S over F2, where S is the shift toward the wall with zero boundary. This matrix is unipotent and invertible. Thus the wall and initial parities are sufficient to reconstruct the eventual integer behavior, and no two distinct parity vectors ever become equivalent.

**Periodic walls.** If the wall has time period P, after retirement the P-step row update is affine with linear part (I+S)^P. Add one constant coordinate; the resulting matrix is I plus a nilpotent matrix of index at most d+1, so the eventual time period divides P times the least power of two ≥d+1. In particular, for a constant-one wall the leftmost column has exact eventual period equal to that power of two. Indeed Δ^d x_d=1 and Δ^(d+1)x_d=0, so its minimal shift polynomial is (E+1)^(d+1). The least n for which this divides E^n−1 is precisely that power of two.

For the proposed 3t≤i envelope, a usable certificate is a binary corridor wall on the relevant time interval together with its bound R and the initial maximum M, not necessarily a permanent run of ones. The recurrence retains the actual times of the ones if the displayed uniform bound is too large. This is a local retirement theorem and does not yet supply the needed wall on the actual prime tape.
