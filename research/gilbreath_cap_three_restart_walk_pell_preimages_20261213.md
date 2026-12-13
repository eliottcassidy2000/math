# Restart walks with a genuine cap-three predecessor

The [uncapped odd-base restart](https://github.com/eliottcassidy2000/math/blob/85e0eda73fe1d28e59ac64f439b60200f9cea716/research/fermat_gilbreath_marked_k4_even_block_restart_20261213.md) asks whether an odd base consists of ones. One row earlier, the candidate heights therefore need successive differences exactly one. The [marked K4/Walsh method](https://github.com/eliottcassidy2000/math/blob/b1bcb365843af6d029680d287f1bc022c08ec09a/07-reflections/tetrahedral-k4-haar-xor-cycle-bridge-codex-20260816.md) motivates keeping the marked integer state after the parity cut. Here the extra condition is actual existence of an earlier row, not just a free alternating parity word.

### Exact count after one predecessor

For a marked parity pattern of length n=2l alternating odd/even, count distinct words w in {0,1,2,3}^n which are the absolute adjacent differences of some word v in {0,1,2,3}^(n+1). Let T_l be their number, and S_l the number whose own adjacent differences are all one. Reversing handles the opposite fixed parity phase. Then
\[
 T_0=1,\ T_1=4,\quad T_{l+2}=4T_{l+1}-2T_l;\qquad
 S_1=3,\ S_2=7,\quad S_{l+2}=2S_{l+1}+S_l.
\]
In particular the passing fraction among *realizable words* is Θ(2^(−n/4)), since the larger roots are 2+√2 and 1+√2. This is a count of distinct words, not a sample weighted by how many predecessors each word has.

**Proof.** Given the first parity of v, every subsequent parity is determined by w. Reflection v↦3−v exchanges the two initial phases, so track a subset of two compatible states at each time: outer O={0,3} versus inner I={1,2}, with one height per state of the indicated parity. Distance 0 keeps the state; 2 switches it. Distance 1 permits all combinations except O→O; distance 3 permits only O→O. Start with both states possible. Store the set of possible states (not the number of paths).

For a whole odd-even pair, the number U of words reaching the full set and the total V reaching a singleton update as (U,V)↦(2U+V,2U+2V). To see this, the even choice 0/2 preserves or exchanges the singletons, so the two singletons always have equal counts after a pair. Before that, from the full set the odd symbol 1 reaches the full set and 3 reaches O. From singleton I only 1 works, reaching the full set; from singleton O both odd symbols work, reaching I and O respectively. The starting vector is (1,0) and T_l=U+V. Its matrix gives the first recurrence.

For the unit-step requirement, immediately after an odd site the possible states are either full with last symbol 1 or singleton O with last symbol 3. After the first odd site each count is one. From last 1 the two-letter extensions (even,odd) (0,1) and (2,1) return to the full set, while (2,3) goes to singleton O. From last 3 the only viable two-letter extension is (2,1): (2,3) fails since the first 3 forced O and the 2 changes O to I. Hence (u,o)↦(2u+o,u). Finish with an even entry: two options after 1 and one after 3. This gives the second recurrence. In particular the freely allowed unit walk (3,2,3) itself has *no* predecessor within the cap.

| n | realizable alternating words | passing the unit-step test |
|---:|---:|---:|
| 2 | 4 | 3 |
| 4 | 14 | 7 |
| 6 | 48 | 17 |
| 8 | 164 | 41 |
| 10 | 560 | 99 |
| 12 | 1912 | 239 |
| 14 | 6528 | 577 |
| 16 | 22288 | 1393 |

Checked all 87,380 candidate words in the table: scan possible end heights 0,…,3 using |i−j|=w_k and count a word once if the end set is nonempty. Test the unit-step condition directly on the word.

### Longer history cuts harder, but never forces the test

At cap three, a height-3 cell at depth t has an entire top footprint in {0,3}. Induct up its cone: a 3 forces the pair 0,3, and adjacent zeros force equality of their parents, so propagate across the zero runs from a known 3 (every expanded row still has a 3). This is the support mechanism behind the [top-cap barcode](https://github.com/eliottcassidy2000/math/commit/f63a68d113a001e2a96c21fda7b75aded32ed8a6). If two 3 sites a distance at most t+1 apart occur in the same row, their footprints form a single interval of 0/3 values. Every site between the two therefore has height 0 or 3. But a unit walk leaving a 3 must pass through a 2. It follows that any passing stretch of n sites with a cap-three history of t≥n−2 rows contains at most one 3.

No fixed or growing history alone forces a pass. For any prescribed depth t, pick a binary tape b so that its t-th difference row has the desired alternating parity stretch: solve the Pascal equations along that row from left to right, using coefficient one on the last new top bit at each site. Compare b and 3b. These are genuine infinite cap-three absolute-difference arrays, with identical parity in *every* cell because D commutes with scaling. At the prescribed stretch their heights alternate 0/1 and 0/3, respectively, so the first passes and the second fails at every step. Adding 1 uniformly to both top rows makes their seeds positive and changes no later difference (first-row cap becomes four). Neither construction models consecutive prime gaps. This shows explicitly where a constraint from those gaps, beyond parity and bounded prehistory, is required.
