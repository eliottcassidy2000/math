# Exact integer decimation of a marked Gilbreath wake

Extend the [two unequal pulses](./gilbreath-two-unequal-splices-sharp-wake-uncertainty.md) and [equal-pulse marked wake](./hadamard-gilbreath-marked-pascal-wake-uncertainty.md). This is exact for all nonnegative magnitudes, not only for equal heights or their XOR shadows.

Let a length-2^K tape x be zero off sites congruent to r modulo 2^b, 0≤r<2^b. Let y be the compressed tape y_j=x_(2^b j+r), and let D be adjacent absolute differences. Then for every valid time t=2^b q+s, 0≤s<2^b,
```
(D^t x)_0 = (D^q y)_0  if r is a binary submask of s,
            0          otherwise.
```
Consequently each live wall time on the compressed tape produces exactly 2^(b−popcount(r)) live times in the original. The same identity transports the actual heights and their histogram, including any chosen threshold greater than zero.

For one bit, an even-supported tape looks like (y_0,0,y_1,0,…). After one row its first element is y_0; after two rows the even positions are D y and the odd ones vanish because their two parents coincide. The odd-supported version (0,y_0,0,y_1,…) has first entry zero in every even row and y_0 in its first odd row; after two rows its odd positions are D y and the even ones vanish. Induction over the number of two-step blocks proves the wall formula at b=1; iteration proves the general formula by removing the lowest bit of r and of t at each step. Finite boundaries cause no issue: every wall entry only uses its first t+1 ancestors.

For example put height 2 at site 1 and height 1 at site 7 of a 32-gap tape. Compress the common odd class to 16 sites, where the pulses sit at 0 and 3. The seven live times lift to 1,3,5,7,15,23,31, with the same seven heights. More generally this gives the same sharp two-pulse minimum on subproblems whose first site is r, whose later site shares its residue class, and whose other entries vanish. For a bounded perturbation of the tape scaled by G, the usual 2^t Lipschitz bound preserves its large-versus-bounded classification at fixed time as G tends to infinity. No statement is made about realizing prescribed skipped-prime jumps in the actual sequence.

This is an integer, nonlinear version of the shared-address lesson from the [carry cylinders](./euler-zeckendorf-carry-stack-supergeometric-depth.md): parity selects which copies of a named event are accessible, while the retained compressed state supplies the actual height. It is not a statement that arbitrary interleaved magnitudes decimate, or a proof about the wall anchored at prime 2.