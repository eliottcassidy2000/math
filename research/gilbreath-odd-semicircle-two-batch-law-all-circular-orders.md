# Two-batch odd semicircles at every circular order 4k+2

Extend the [six-band one-semicircle result](https://github.com/eliottcassidy2000/math/blob/bd302fc2f999c465f3e090f8ef5d9842199c9fbe/research/gilbreath_six_circular_runs_two_batch_semicircle.md). On a circle of 2r alternating bands with odd r, the opening consists of repeats of one r-band semicircle. Bits are pooled interval responses; e may lie and s may be erased. Put B=2e+s+1. For odd r>=3 the exact best two-batch cost in this opening family is
```
ceil(((r^2+1)/(2r)) B).
```
In particular 6,10,14 bands have coefficients 5/3,13/5,25/7. The unrestricted two-batch optimum can be smaller. The case r=1 is the directly available verdict and costs B.

After t first reports with h erasures, if both halves survive with remaining lie allowances a,b, then a+b=2e-t+h. Neighboring opposite pairs around the full circle require (r-1)(2a+s-h+1)+(r-1)(2b+s-h+1)+2(a+b+s-h+1) distance units. Every interval report contributes at most twice, giving a finishing cost at least r(B-t). This is attained: in each half match its r-1 internal change boundaries in pairs. Each interval from that matching distinguishes every unlike pair in its half at least once across the bank, since those pairs span an odd number of boundaries. Repeat each such interval by the required within-half distance. Add a+b+s-h+1 copies of the original semicircle to separate all cross-half pairs. These interval queries are all permitted in the circular menu.

If one half survives, the same internal matching needs at most H=(r-1)B/2 reports. This is also an unconditional lower bound for the worst finishing cost: on an unerased honest opening one half has no discrepancy, and distinguishing partners across its r-1 internal boundaries requires H reports, whether or not the other half survives. Both halves can survive exactly when t<=B-1: erase enough opening bits, then split the rest between the two lie allowances. Thus for t<=B-1 the worst total is t+max(H,r(B-t)), and above that it is t+H. Its minimum is H+ceil(B-H/r), as claimed. No extra lower bound is asserted for openings mixing different semicircles.
