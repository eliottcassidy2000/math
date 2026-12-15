# Mod-52 and mod-56 charts certify the 282-gap guard without identifying its marks

Keep the two outer source endpoints at offsets −22 and +246, both labels straddling the actual 282 gap, and the increasing order of the source labels. The same optimal 30-cell local stepped guard works in each raw chart below:

| Ordered residue modulus | Excluded divisors | Exact anchors | Lifts | Depth-235 rows, with multiplicities |
|---:|---|---:|---:|---|
| 52 | 3,5,7,11 | 4 | 6,912 | 1,512 and 5,400 |
| 56 | 3,5 | 4 | 3,456 | 288, 1,440 and 1,728 |
| 64 | 3 alone | 4 | 360 | 132 and 228 |
| 64 | 3,5 | 2 outer | 3,648 | 48 and 3,600 |

The first two rows trade a smaller residue modulus for some named wheel arithmetic. The third separates the cap objective from the [two exact mod-five exclusions needed to reconstruct the marks](https://github.com/eliottcassidy2000/math/blob/89a04a1e708e9fbc7facbc1cf5456beb729646fc/research/gilbreath_282_guard_mod64_two_wheel_exclusions.md): every one of the original 360 lifts already passes the 30-cell guard even though 228 change the reference marks. The fourth independently agrees with [Hardy’s two-anchor calculation](https://github.com/eliottcassidy2000/math/blob/9cf097b58dd6950a391ea19310e0d682e0ab29fd/research/gilbreath_282_guard_two_anchor_arithmetic_fiber_20261215.md).

## Exact method

For each segment between anchors, start with the least positive gaps in the ordered residue chart. If the modulus is M, each actual label is its least-lift label plus M times a nondecreasing integer. Use a backwards cumulative count on these integer states, excluding each named divisor at each step; then backtrack only feasible increasing lifts. The sharp lower bound on the common guard cost follows either from the actual row, which is among the lifts, or from the union of all hot cells. The [standalone replay](https://github.com/eliottcassidy2000/math/blob/08627d4ea1b061b758b5e7399f5a78f4b47358e5/research/replays/gilbreath_282_guard_without_exact_marks.js) checks the original four plateaus and re-optimizes the joint hot-cell union by a prefix dynamic program. For every chart the maximum hot depth is 244 and the full replayed strip is cold at 245. This verifies a local finite strip, not the entire shallow baseline or other prime windows.
