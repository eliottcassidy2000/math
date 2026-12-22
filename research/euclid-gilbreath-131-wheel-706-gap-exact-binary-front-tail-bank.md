# Gilbreath cutoff-131 wheel splice: exact binary-front / multistate tail advances all 64 ranks to 706

**Finite rigorous certificate for the same fixed-earliest-prefix indexed wheel model** as [704-gap proof](https://github.com/eliottcassidy2000/math/blob/39d0540ebfc8672cfdd7e9747c0b921dbb55ad05/research/euclid-gilbreath-131-wheel-two-step-correlation-704-gap-splice.md). Every selected rank and all splice lengths 1–706 are now certified, giving 45,184 rank–length families. The next unresolved local relaxation is length707 at rank180715 (upper9 even after exact small tail state propagation). This is not an actual failing tape or a proof of Gilbreath for all primes.

## Exact local projection, including old binary drivers

Use [Cauchy's exact two-row triple projection](https://github.com/eliottcassidy2000/math/blob/03bfc0bc58c787c3f0290bd909f29e0a34424874/research/cauchy-gilbreath-exact-two-row-triple-parity-image-holes.md) on previous parity boxes, including exact frozen-prefix drivers where j=0,1. Obtain D1,D2,D3 directly from the last R+2 frozen raw half-gaps up to row R=120, then once the frozen reference is binary, from its parity tape:
```
D1(r)=z[r], D2(r)=z[r] XOR z[r+1], D3(r)=z[r] XOR z[r+2].
```
These are the consecutive left neighbors of the appended strip at row r. They come from repeated absolute differences while entries are binary, so Lucas parity is exact. Intersect the usual interval bound with the exact two-row lower and upper whenever the current conventional upper exceeds1. At depth three use direct tuple enumeration on the four parent boxes whenever their product of cardinalities is ≤256. This small-activation condition does not omit any valid input: when it is false, simply keep the previous valid bound.

Run the [standalone C++ replay](https://github.com/eliottcassidy2000/math/blob/6c069bd07d5e37704817f78bef3553e16e3976b7/research/code/euclid_gilbreath_exact_two_row_and_small_three_row.cpp), compiled with C++17 O3:
```
./replay 850 0 2
```
Exact output lists first global interval failure706, unique rank180715, upper2. All 64 selected ranks certify lengths 1..705. The earlier bottleneck rank180719 moves from705 to711, upper5 there; exact tri alone achieves the same boundary at rank180719, and the additional three-row cuts improve some intermediate boxes. No claim that every local cut is necessary.

## Switch from marginal intervals to actual joint tail states

A box relaxation loses shared-middle information at each iteration. Late in the array most of that information can be recovered cheaply because every active appended position before a moving frontier has become binary. After r≥R the old frozen left driver is binary, so by the recurrence every binary prefix remains binary and its precise bit is determined by the parity.

Choose a target column j with eventual apex row k+j. At a row r0<k+a, suppose all active columns strictly before a are binary, and the last segment [a,j] has at most six columns with box cardinality product ≤100,000 and largest upper ≤1023. Initialize the exact state bank as the full Cartesian product of these parity boxes. This is a superset of the true joint states, not an assumption of independence at later rows. Each subsequent row acts synchronously by absolute difference with the previous member on the left, feeding the exact earlier binary driver to the leftmost position. Once an index reaches its apex, use its final value in the update of its right neighbor that very row, then remove it from future rows. Canonicalization/deduplication of entire tuples is exact. All values remain ≤1023; pack ten bits per site, never replace a vector by its marginals. Thus the exact maximum of the final coordinate over this propagated state bank is a rigorous upper bound for the actual apex of every compatible completion.

We also use [Hardy's fixed-depth boundary fold](https://github.com/eliottcassidy2000/math/blob/fd33ee43a8f2b1f41ca700d8d01a8de654248de8/research/hardy-gilbreath-fixed-depth-exact-box-image-and-sharp-gap.md) for depths 3,4,5: condition on the interior boxes (product≤128), fold each exterior parity interval against the fixed consecutive inner difference rows, then take the exact final difference hull over the two independent outer intervals and union over interior choices. This keeps lower as well as upper. Additional frozen drivers D4,D5 are obtained analogously from the frozen raw suffix and, after R, from the Pascal subset parity of z. These local cuts alone do not repair the old rank180715 length706 final upper2.

Run [the exact boundary-fold and entire-tail replay](https://github.com/eliottcassidy2000/math/blob/8c7c78488fa0870a317fcc9002d2260781581f2d/research/code/euclid_gilbreath_boundary_fold_exact_tail.cpp) at the selected failure:
```
./replay 730 180715 5 706 730
```
It begins the 706-length tail at *row181359*, index701 (zero-based), width5, and peak bank size 89,760. It returns **exact maximum0 rather than interval upper2** at the final apex. Hence every compatible completion is certified for length706 at rank180715. The preceding all-rank run certifies all other rank-length families up to706. No new witness assumed; all possible local tuples are transported exactly.

The next rank180715 length707 still permits9, even with the exact width-five tail bank (peak75,712). Lengths708,709,710 give upper14,29,29. Rank180719 length711 permits5 even with tracked width-six bank. These are relaxation values, not physical prime-gap counterexamples. Enlarging the tail at length707 to six columns and 729,000 initial states did not improve9; earlier correlations or actual indexed prime spacing are needed to advance it.

## Three archival routes

- [July THM-2976 binary-clock parity for critical-run deficit ledgers](https://github.com/eliottcassidy2000/math/blob/ca6f0d4dd0fc655079812a9986f948736d430a52/01-canon/theorems/THM-2976-binary-clock-parity-for-critical-run-deficit-ledgers.md): a forced parity ledger is independent of some hidden choices, yet controls a named first odd corner. Here the exact binary prefix becomes a known one-bit driver, detachable without forgetting the tail magnitudes.
- [October THM-4563 Collatz tube theorem and independent audit](https://github.com/eliottcassidy2000/math/blob/785e3ccf9d6630f085d064d091c947bbf52df645/01-canon/theorems/THM-4563-tube-theorem-odd-critical-points-of-real-collatz-extensions-shadow-integer-orbits.md): a certified enclosure propagates the allowed actual orbit while the enclosure itself may include many unrealizable points. The finite tail bank similarly needs valid outer inputs, not a claim that all local states correspond to primes.
- [October finite-state guarded reset-debt barrier](https://github.com/eliottcassidy2000/math/blob/885d370fb328359cca48387722f874f5e39af248/05-knowledge/results/guarded_reset_debt_20261020/FINITE_STATE_BARRIERS_ADDENDUM.md): exact finite carriers can have barrier certificates without universally covering native arithmetic starts. Our tail certificate is stronger than separate interval debt but still only for the stated finite splice.

The new [prime-power coset omission vs online repair obstruction](https://github.com/eliottcassidy2000/math/blob/bdfbddf7630119007bb899f1b3ca2320eb92ac4d/research/cauchy-affine-prime-power-coset-omissions-last-line-erasure-obstruction.md) similarly warns that a quotient with correct static counts does not control the actual chronology. Here retaining the joint tail through row order is exactly what changes the upper bound2 to0. The missing infinite step remains an adjacency-sensitive input law, not larger finite enumeration alone.
