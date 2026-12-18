# A missing reverse inequality creates the rightmost Gilbreath aperture defect

The [reverse-complete driver test](https://github.com/eliottcassidy2000/math/blob/334a33db99667861fe35cf8c0c80e62a15134687/research/gilbreath-reverse-complete-driver-sharp-terminal-aperture.md) is an exact equivalence. Fix nonnegative integer half-gap drivers b_0,…,b_(T−1), total S. Write V(h) for their ordered absolute-difference composition on h≥0, so when the previous leading value is 1 the next leading apex is |2V(h)−1|.

If every b_i≤1+Σ_(j>i)b_j then the original theorem gives V(h)≤1 for every integer 0≤h≤S+1. Conversely, take the **last** violated inequality, at b_i=b. Let A=sum before it and R=sum after it. Thus b≥R+2. The last failure in the entire nominated aperture is exactly

    h*=A+b−R−2=S−2R−2,

and there the output is V(h*)=2, i.e. leading apex **3**, independent of the magnitude of the defect.

At h*, the earlier prefix translates (the initial value is at least A), so b reflects its input b−R−2 to R+2. The suffix translates R+2 down to 2. For h>h*, we still have initial h≥A. If h≤A+b, reflection gives a suffix input in [0,R+1] and the suffix is reverse complete by our choice of i. If h>A+b, direct translation gives a suffix input in [0,R+1] all the way to h=S+1. This proves that no later h in the aperture fails.

In fact the exact length of the terminal winning interval *within the aperture* is 2R+3 (the integer half-gap sites h*+1 to S+1). Across the reflection at b, these are the two copies of the suffix's aperture sharing their top/contact point. The named failing site sees the first integer just past the right-hand suffix aperture rather than a large particular coin. For the full aperture it is thus enough to prove, and necessary to prove, the reverse inequalities. For the particular true next prime it is not necessary: one only has to avoid the reflected holes that reach its own h.

This uses the repository's marked-first-crossing distinction from [the Collatz moving wedge](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-moving-wedge-first-hit-and-long-signed-joins.md); the translate–reflect–translate word retains the boundary through both maps rather than bounding every intermediate value. The example aperture at q=31469 from the earlier note has S=2422 and terminal width 2424 in half-gap units, with no internal defect.

Exact sanity check: all 10,000 ordered lists of four drivers in {0,…,9} agree with the formula under exhaustive evaluation of their respective integer apertures. The argument itself is independent of the finite check or primality.
