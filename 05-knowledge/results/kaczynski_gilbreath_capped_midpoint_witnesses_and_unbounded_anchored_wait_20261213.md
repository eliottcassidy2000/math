# Exact small-driver synchronization and unbounded anchored waiting

Euler's [million-prefix replay](https://github.com/eliottcassidy2000/abstract-structures/commit/9616451f20d47be3dc934bb346fc32e4f8163dec) has zero terminal-replacement failures and longest first merger at 140 steps. The [actual consecutive-prime double cliffs](https://github.com/eliottcassidy2000/math/commit/0a5aa04bc85d3edb5d957d6e9512f635f5b1cd81) explain why the integral lift matters. The new results are an **exact** certificate for capped drivers 2 and 3 (not just binary), a first-merger midpoint census, and an unconditional obstruction to any uniform waiting-time bound **even on prefixes from 3**.

Let F_c(x)=|x−c|. A nontrivial parity shelf consists of every integer of a fixed parity in [l,h], where h≥l+2. Under one fold its image is again a parity shelf: in its ordered input list consecutive outputs differ by 0 or 2 in absolute value, so every intermediate same-parity value occurs. The upper endpoint is max(|l−c|,|h−c|); the lower endpoint is the distance from c to the input progression. A nontrivial shelf can collapse only when it has exactly two values h−2,h, and c=h−1. Indeed a fiber of F_c has at most two points, and the two values must be equidistant about c.

## 1. A sharp weighted budget for drivers bounded by two

Take a nontrivial shelf of upper height B≥2 and a string c_j∈{0,1,2}. Let T be the first tick at which S_T=Σ_{j≤T}c_j≥B−2, counting t=0 as a possible crossing. If no crossing occurs, there is no merge. Otherwise exactly one of the following occurs:

* If S_T=B−1, the shelf merges at T (the final driver of this weighted descent was 2 at height 3).
* If S_T=B−2, the shelf is **exactly {0,2}** at T; the first subsequent 1 merges it, and arbitrary intervening 0s and 2s do not.

Until this crossing, the upper endpoint is B−S_j and no collapse is possible. If h≥4, h−c≥c−l and the upper endpoint is h−c; the top adjacent pair cannot collapse since its midpoint h−1>2. At h=3 the only nontrivial possibility is {1,3}; a 1 takes it to {0,2} and a 2 collapses it. At h=2 the only nontrivial shelf is {0,2}. This proves necessity as well as sufficiency, also when B=2. The binary bound B−1 follows by forbidding the double step, but in general the **one-unit overshoot itself can be the merger**, with no final 1.

## 2. Capped-three drivers require a finite phase

For c_j∈{0,1,2,3}, while the upper endpoint h≥5 it still moves by h↦h−c and no collapse is possible. For h=5 at worst c=3, the lower bound l≥1 gives c−l≤2=h−c; higher h is easier. The midpoint of the top pair is h−1≥4, so the two cannot collide with an allowed driver. Once h≤4, the complete nontrivial state table is:
```
state               c=0       c=1       c=2       c=3
A=[0,2]             A         merged    A         C
B=[0,4]             B         C         A         C
C=[1,3]             C         A         merged    A
E=[2,4]             E         C         A         merged
```
The bracket denotes the corresponding parity progression. The table is direct evaluation of |x−c|. Once one nonzero step removes B or E, there are just two nontrivial phases: 3 exchanges them, 1 kills A and sends C to A, and 2 kills C and leaves A. In particular **2 followed by 1**, with any zeros between, resets all shelves with upper height at most four; it is the unique shortest nonzero universal reset word for this set of states. This follows from the sets of survivors after a first nonzero letter, which are {A,C} for 1 or 3 and {A} for 2. No single letter eliminates all four. For larger capped drivers the same endpoint method works, but the cap-three tail gives a genuinely small exact interface in place of the full integer heights.

## 3. New statistic on the actual anchored million

Index the odd-prime half-gaps from 3 by g_j. The t-th driver (zero-based tick t) of the terminal g_j is the unchanged array entry (D^t g)_(j−1−t); stop at t=j−1, at its own apex. Accumulating the **value of the driver at the first merge**, not just the waiting time, gives the following counts on the first million g_j:
```
already singletons                     86,027
nontrivial shelves first merged at 1   542,322
at 2                                  223,666
at 3                                   43,144
at 4 or larger                        104,841
```
There are no unresolved shelves before their own apex in the scan. The cap-three test describes the complete behavior of each suitably capped tail, but 104,841 first mergers here actually use a larger driver. This does not rule out sufficient later binary certificates; it rules out explaining *every first merge* by a binary or cap-three segment.

The largest observed first-merge driver is 69, on the gap 6,034,403 → 6,034,411. Immediately preceding normalized gaps are 3,73,2,3, so the drivers in order are 3,1,70,69. The shelf trajectory is [0,4]→[1,3]→[0,2]→[68,70]→{1}. This is a four-tick integral return, not convergence along a persistently decreasing cap. A smaller example testing the E row is the gap 1657→1663, with drivers 10,5,3: [1,3]→[7,9]→[2,4]→{1}. For the longest-delay witness at 15,203,977 the last 12 drivers are 1,0,0,1,0,0,0,1,0,0,0,1; its ending does use the small-state descent.

For replay, use Euler's one-row stream with counters on the already-singleton shelves and on each actual merge, before updating the row. At merge verify that the previous endpoints differ by 2 and c=(l+h)/2, then count that c. In the reported run all 913,973 nontrivial shelves meet this check, and direct small-cone evaluation supplies the examples. The histogram is a new finite statistic, not evidence of a uniform cap.

## 4. There is no uniform first-merger time on anchored prefixes

Fix d. The double-cliff construction supplies a fixed bounded block of at least d internal prime half-gaps, followed by an actual exterior half-gap R as large as desired. Use the last d gaps of the bounded block immediately before R, and let B₀ be their maximum. During the first d ticks the unchanged drivers of the anchored terminal-R section depend only on those last d gaps. Each is at most B₀ by the max principle. The parity representative starts at 0 or 1 and stays at most max(1,B₀); the true R section stays at least R−dB₀. Choosing R>dB₀+max(1,B₀) precludes merging through tick d. The prime block can be chosen arbitrarily late, so the anchored diagonal contains these ticks before its apex. This argument is about the genuine fixed prime-3 anchor, even though it uses local data near the far end.

Therefore no fixed number of initial update steps suffices for **all** anchored prefixes. This is consistent with finite scans, and with eventual merger before each own apex (which remains unproved). The remaining quantitative problem is to prove a varying waiting-time bound strictly shorter than the distance to that apex, or derive an independent anchored height constraint. Even such a one-terminal theorem would not justify simultaneous replacement of earlier gaps without a further compatibility argument.

## Archive transfers

- [Exterior square-sum Moore midpoints](https://github.com/eliottcassidy2000/math/commit/7804e69d5d8b89752c20a7e11be9e453a60efee8): a path can change what midpoint is actually accessible. The actual merger at 69 appears only after the shelf transports to [68,70], not in the initial height range.
- [Median matching cubes from binary tree-cut fibers](https://github.com/eliottcassidy2000/math/commit/6bc3ba2662f5ccbb54e297fbb7033de3210e2aa2): a structured fiber can be losslessly represented by fewer data than its list of lifts. A parity shelf is determined by its endpoints, but the orientation of a collapsed pair is not in the merged value.
- [The fractional Cayley-bit ruler](https://github.com/eliottcassidy2000/math/commit/aac4f81350c7f29a24b682e51911cb4c41b48749): changing scale calls for a marked unit. Here the exact crossing takes place in the accumulated numeric driver sum, not in the clock count of positive cells, and the one-unit overshoot changes the outcome.
