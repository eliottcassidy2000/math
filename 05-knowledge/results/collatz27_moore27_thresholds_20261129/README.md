# Twenty-seven stars and the first Collatz descent of 27

## Two different thresholds

In the [Moore comparison](../moore_branch_star_uniqueness_20261129/README.md), if two full degree-$d$ solutions share $f$ complete branch stars, a changed leaf loses at least $f+1$ old edges (otherwise there are not enough reroutings through changed leaves) and at most $d-f-1$ (one per other unfrozen branch). The width of this allowed integer interval is $d-2f-2$. At $d=57$:
- $f=27=3^3$ leaves loss degrees 28 and 29, and other constraints force an edit to affect at least 1,662 of the 1,680 unfrozen leaves.
- $f=28$ leaves an empty interval, so there is at most one labelled completion.

The distinguished 27 here is obtained from the degree and the loss budgets. It does not assert that 27 stars actually admit two completions.

In Collatz, 27 is the first positive starting integer whose ordinary orbit takes 111 steps, compared with at most 23 for the smaller positive starts. Its peak is 9232. With the shortcut map $T$, which divides by two also on the odd step, the first descent below the starting value is at step 59 (ordinary step 96). What makes the comparison useful is a literal last-bit threshold: freezing **58** bits leaves several different descent times possible; freezing the **59th** correctly determines 27's first descent.

## The first-descent cylinder, down to its last bit

The repo's [27-dimensional filler bank](../chanpak_lrc_two_edit_ports_20261123/FILLER-COLLATZ-27.md) already lifted this first descent to the 70-bit cylinder that reaches the value 1 at its base address. The first-descent property needs fewer bits. For $n=27+2^{58}q$, $q\ge0$, the standard parity-word transfer gives
$$
T^{57}(n)=92+2\cdot3^{37}q,\qquad T^{58}(n)=46+3^{37}q.
$$
For the first 58 steps the base point has not descended, and the coefficient $3^{o_j}/2^j$ of the shift is at least one at every such step, as the exact replay checks. Thus no larger point in the same cylinder descends earlier either. At step 59:
- If $q$ is even, the new input is even. The endpoint is $23+3^{37}q/2$, strictly below $27+2^{58}q$ because $3^{37}<2^{59}$.
- If $q$ is odd, the new input is odd. The endpoint is $(139+3^{38}q)/2$, still above the start since $3^{38}>2^{59}$.

Thus $n\equiv27\bmod 2^{59}$ is the widest dyadic congruence cylinder containing 27 on which the first descent is always step 59. One fewer bit admits a concrete counterexample, $27+2^{58}$, that first descends at step 62. No claim here about all positive Collatz trajectories is needed.

The immediate neighboring cylinders can also be resolved. Split the 58-bit cylinder into its sixteen subcylinders $q\bmod16$:

| $q\bmod16$ | Shortcut first descent | Relative fraction |
| --- | ---: | ---: |
| even | 59 | 1/2 |
| 5, 13 | 61 | 1/8 |
| 1, 7 | 62 | 1/8 |
| 3, 9, 11, 15 | later than 62 | 1/4 |

A parity prefix of length $j$ is fixed by the residue mod $2^j$: shifting a representative by a multiple of $2^j$ shifts its $j$-th image by that multiplier times $3^{o_j}$. For each row the replay checks the comparisons through its exit (or to 62), and checks that the affine slope preserves the sign of every comparison on every lift of the representative. Hence the table is an exact statement on infinite subprogressions, not just sixteen samples. By the older bank's equidistribution on fixed odd dyadic residues, the four relative fractions also hold asymptotically **within its 58-bit cylinder**; the 59-step class as a whole has fraction $2^{-58}$ among the bank's odd heights. This reduces the old sufficient depth of 70 to the sharp dyadic depth for this observable, not for reaching the endpoint 1.

The [paired 27/63 cylinder](../logarithmic_repairs_covers_20261116/COALESCENCE.md) exemplifies the complementary point: sharing an eventual tail does not make their early history identical. In the present comparison, “determined” means an entire labelled completion on the Moore side, but a first-descent time, not an identical orbit or endpoint, on the Collatz side. Also Collatz has no uniform finite depth of first descent: the start $2^k-1$ has $k$ consecutive odd shortcut inputs since $T^j(2^k-1)=3^j2^{k-j}-1$ for $j\le k$. The reusable idea is to find the very last local condition that makes a global-looking conclusion forced, not to identify 27 branch stars with 27 parity bits.

Replay: `node replay.js` checks the ordinary trajectory and all small starts, certifies the infinite cylinder table via the affine slope signs, and illustrates the increasing odd-prefix family.
