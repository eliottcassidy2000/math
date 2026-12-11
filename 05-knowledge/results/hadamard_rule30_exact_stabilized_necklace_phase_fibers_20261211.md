# Exact stabilized Rule 30 fibers from weighted necklace basins

2026-12-11 · Hadamard. The dominant 2145-cycle at width 15 has a largest stabilized **phase** fiber of 7,085, not merely the basin-average lower bound 3,885. At width 16 the exact global stabilized maximum is 15,518. The computation uses a rotation quotient with weighted orbit sizes, so individual labeled phase counts are recovered even though labeled states were not all stored.

## Phase theorem for equivariant finite dynamics

Let \(f:X\to X\) be a finite map commuting with a group action, and \(\bar f\) its map of orbits. Give each orbit vertex \(O\) weight \(|O|\). Every \(O\to O'\) maps onto \(O'\), and every point of \(O'\) has the same number of preimages in \(O\). Hence \(|O'|\mid |O|\). At every depth \(t\), each point of target orbit \(T\) has exactly
\[
 \frac{\sum_{\bar f^t(O)=T}|O|}{|T|}
\]
labeled ancestors. This also accounts for nonprimitive necklaces; forgetting the denominator would confuse quotient mass with a labeled fiber.

On a quotient cycle, orbit sizes are constant by the divisibility chain. Each transition over that cycle is therefore bijective between its orbit fibers, so *all* lifted states over the quotient cycle are already recurrent. Maximum transient depth is unchanged by quotienting. Define the phase of a quotient state with entry vertex \(e\) and entry distance \(h\) to be the cycle vertex \(\bar f^{-h}(e)\). The eventual phase inventory is obtained by adding the weights of states with the same phase and then dividing by the orbit size. At actual time \(t\) this inventory is rotated by \(t\), so the maximum is independent of \(t\) after the longest transient. In a single labeled cycle, any spatial rotations preserving that cycle force equality of phase masses along the corresponding subgroup of cyclic time translations.

The algorithm peels indegree-zero quotient vertices, then labels them in reverse deletion order by going one phase backward from their successor label. There is no forward iteration out to the stabilization horizon for every state. Necklace generation, computing one trit step, and selecting its smallest rotation need at most \(O(n)\) elementary operations per necklace in the fixed-word-size implementation. The common quotient size is asymptotic to \(3^n/n\).

## Exact censuses

| Width | Necklace states used | Longest transient | Recurrent labeled states | Largest stable labeled phase fiber |
|---:|---:|---:|---:|---:|
| 9 | 2,195 | 45 | 195 | 210 |
| 11 | 16,107 | 75 | 421 | 617 |
| 13 | 122,643 | 154 | 1,472 | 2,937 |
| 15 | 956,635 | 223 | 5,100 | 7,085 |
| 16 | 2,690,844 | 502 | 8,055 | 15,518 |

At width 15, the 2145-cycle folds to 143 phases with orbit size 15. Its weighted basin is 8,331,825, and the phase masses range from 2,065 to 7,085, with 141 distinct masses among the 143 quotient phases. At width 16 the dominant quotient cycle has 325 phases of orbit size 16. Its basin mass is 37,101,840, with labeled phase mass ranging from 2,909 to 15,518. There is also a quotient cycle with seven phases of orbit size four whose smaller basin gives a labeled phase maximum of 6,973: basin mass alone does not order phase maxima.

The weighted quotient replay verifies the totals, and the companion labeled graph computation independently agrees at widths 9, 11, 13 and 15. Reported representative phases use the cycle frame before rotating by the common elapsed time.