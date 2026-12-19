# Sharp critical Collatz bounds: the pointwise target test is equivalent to bounded stationary ratios

Use the notation U_n(y) and μ from [the exact-time coupling](collatz-critical-stationary-law-exact-time-coupling.md), with the root y any 3-adic unit. Then the following are equivalent:

1. All cylinder density ratios of μ against Haar lie between two fixed positive constants.
2. For all sufficiently large n and all positive odd unit roots y, U_n(y) lies between fixed positive multiples of (4/3)^n, uniformly in y.

The implication from 2 to 1 follows by averaging and taking n→∞ at each fixed precision. For the other direction, the [stationary weight argument](euler-collatz-critical-stationary-measure.md) supplies a uniformly bounded positive path weight on almost every root and its whole admissible inverse tree. The upper bound follows at each exact time by an antichain. For the lower, its geometric overshoot bound gives a fixed L and Ω((4/3)^N) prefix-free inverse paths with total costs in [N,N+L], uniformly in the root. The finite paths transfer from a good 3-adic root to any desired positive odd unit root by a sufficiently long congruence. It remains to repair the overshoot without changing the root or counting the same inverse history twice.

**Two-branch exact clock.** From any positive odd unit y and for any residual time r≥19, choose a in [1,18] and b=r−a. The two inverse steps produce
```
x1=(2^a y−1)/3,
x2=(2^r y−2^b−3)/9.
```
Choose b modulo 6 by 2^b=2^r y−3 mod 9; the right side is a unit and 2 generates the units mod 9. Among the three lifts modulo 18, precisely one makes the numerator zero modulo 27, since 2 generates the units mod 27. Pick either of the other two and take the representative a in [1,18]. Then x2 is an odd positive unit, x1 is integral and odd by reduction of the congruence mod 3, and x1 is a unit because 2^b x1=1 mod 3. Positivity follows since the first inverse output, if integral, is at least 1; the second also is. This gives at least two distinct marked repairs. For r≤18 no universality is asserted.

For target time n take N=n−L−19. Each stopped history has at least 19 and at most 19+L steps left. Repair it as above. Prefix-freeness keeps outputs distinct as histories. For roots outside the 1↔2 cycle that already reach 1, these histories are also distinct as integers (the deterministic accelerated map recovers the history and a second length would put the root on a cycle). This exact-time statement strengthens the sufficient stationary-law test to an equivalence for a *uniform-in-root* assertion. Neither condition has been established, and neither is being asserted equivalent to a sharp estimate at a single root.
