# Sharp zero-run compression at cap three, all widths

Let r be the number of columns and append a permanent zero at the right. Put n=r−1 and P=2^ceil(log₂ r). For cap three, every zero-run map has an equivalent run of length at most
\[
 2(r-1)+P-1.
\]
The representative can be chosen *without knowing the initial state*. This bound is sharp: some single orbit has transient exactly 2(r−1) and least period exactly P. It extends the [sharp cap-two and integer period comparison](https://github.com/eliottcassidy2000/math/commit/7acd023d7aa9db25566f7bb66eb25ff47cf09c37), the [short-width cap-dependent bound](https://github.com/eliottcassidy2000/math/commit/df34a5feaace16483e95f9283049b4e861d24915), and the [finite-state neutral-run bound](https://github.com/eliottcassidy2000/math/commit/8ec39b25c9d509793866bd520330cb27512ea6a0). The point is that the two guards, height versus parity, can be used successively.

## Upper bound: compare whole rows P apart

Without a top height in {1,2}, all heights are 0 or3 and the result is immediate from the binary shift map S=I+shift over F₂, with S^P=I. Otherwise let j be the rightmost initial height in {1,2}. The suffix to its right stays 0/3 and is P-periodic. Column j stays 1/2 (the only drivers are 0 and3), so its value is determined exactly by its parity and is P-periodic too. At row n and later, all columns through j are capped at two: a 3 requires an all-0/3 top footprint, while any such cone contains j. For the footprint fact, start from the 3 at the apex, reverse one row, and propagate from a known 3 across adjacent zeros, which force equality of their parents.

Now write k for the rightmost initial odd entry. Column k stays odd in parity and all columns strictly to its right have always been 0/2 and hence P-periodic. If there is no such k the entire strip is 0/2. Any difference between row n and row n+P is thus at a column i<j and i≤k; its shared parity is even and only the 0/2 marker can differ.

In the cap-two region, the difference between these two marker tracks obeys the usual gated XOR: a mismatch can propagate only through a comparison with both parents even, and some marked source must survive such a path to row n. No mismatches enter at j. For a path surviving d steps to exist, the underlying parity on the entire earlier interval [i,i+d] must be zero. This is the [first-hit cone argument](https://github.com/eliottcassidy2000/math/commit/dd114d872054720e8ea2ad9d6444546ed0ee2c02): in reverse, each newly exposed endpoint is the only top parity not yet known zero in the sibling's Pascal read, and has coefficient one. It applies even if the earlier top interval extends outside the cap-two region, because the argument there is on parity alone.

Take d=n. Every candidate interval from a column i≤k now contains column k, whose parity at row n is one. So row 2n equals row 2n+P in every cell. The equality persists under T, and all later times reduce to their phase in [2n,2n+P−1], uniformly across inputs.

## Extremizer at each width

For r≥2 let the initial binary word p be the unique inverse image of the all-one vector under S^(n−1). It exists since S^P=I, and its final bit is one. Lift p to initial heights by replacing every one except the last with 3, retaining the last as 1. At time n−1 the entire parity is all-one. The leftmost cone cannot yet meet the last 1, so its odd height is 3. Every other cone meets the last 1, excludes 3 and therefore has height exactly 1. Thus rows n−1 and n are
\[
 (3,1,\ldots,1),\qquad (2,0,\ldots,0,1).
\]
In the next n−1 rows the leftmost cone cannot yet meet the last 1 of row n, and the lone 2 keeps the leftmost height at 2. At time 2n the entire strip is binary by the cap-two guard, and stays binary. Hence the transient is exactly 2n. The marked rightmost 1 gives Pascal rank r, so the eventual least period is P. The last cyclic phase's first visit is exactly 2n+P−1. For width one all states are already fixed.

**Replay.** All 87,380 states with widths one through eight agree between rows 2n and 2n+P. For each width the stated inverse Pascal construction attains the upper bound. Examples: width 4 takes initial (0,0,3,1), transient 6 and period 4, so the bound is 9; width 8 takes (0,0,0,0,0,0,3,1), transient 14 and period 8, so the bound is 21. This compresses an actually zero boundary segment; it does not predict one for primes or apply at larger caps (the higher-cap integer cycle already violates the binary-period premise).
