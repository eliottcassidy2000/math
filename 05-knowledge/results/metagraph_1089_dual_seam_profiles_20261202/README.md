# Two readings of 1089 on the same metagraph seam

The [fixed-height SCC catalogue](../chanpak_terminal_profiles_20261122/SCC-FIBRES.md) records \((H,Z(2),Z(3))=(9,144,1089)\) for the ordered join of two directed triangles. Here \(Z(q)\) counts covers by \(q\) ordered directed paths, with empty paths allowed. The [dyadic-square rail](../chanpak_square25_dilation_20261123/SQUARE-RAILS.md) realizes \(1089=33^2\) as an ordinary Hamiltonian count, as well as its neighbors 1085 and 1087. The [level-11 twist](../level11_palomar_fibonacci_surgery_20261201/README.md) has conductor \(33^2\) for separate arithmetic reasons. We now realize the two tournament roles of 1089 inside the same \(8+9\) seam construction.

## 1089 as a third-slot multiplier and as a height multiplier

All profiles \(Z(q)\) multiply over an ordered join, since each labeled path must visit the blocks in their prescribed order. At the same time, a doubly pinned seam collar with split \((1,1)\), inserted in mirrored positions, preserves both black-bundle multiplicities, by the [exact seam rule](../metagraph_catalan_persistent_bundles_20261201/README.md).

* **Height \(9\), third read \(1089\).** A directed triangle has \(Z(3)=33\): 9 covers use one slot, 18 use exactly two, and 6 use all three. Two mirrored triangle collars add six vertices, multiply the ordinary source height by 9 and \(Z(3)\) by \(33^2=1089\). Thus the previously reported four-triangle \(81\) pump multiplies the third read by \(1089^2\), without changing the \(8+9\) bundle.
* **Height \(1089\).** A six-vertex core with source tiling mask 57 has \(H=33\). Target mask 29 and reflected target 712 accept exactly one complementary source presentation each, respectively masks 993 and 567, with both endpoints pinned. Two mirrored copies of this core therefore add 12 vertices, multiply the ordinary source height by \(33^2=1089\), and still leave the split \(8+9\). No tournament on at most five vertices has height 33, as exhaustive order-five enumeration gives maximum 15 and appending sinks preserves height. Thus 12 is optimal within the construction using two identical height-33 source collars. This does not assert an optimal global edit cost.

In particular, the fixed \(8+9\) split supports source-height factors \(9,25,1089\), with vertex costs \(6,8,12\) respectively. This is still multiplication of realized heights, not a way to select arbitrary odd integers or a transfer from the conductor to the tournament spectrum.

## Equal order, equal height, equal bundle, unequal third read

The alternate height-33 collar joins a width-three triangle and a width-five height-11 core. The latter uses source and target mask 6, with reflection 20; the pinned source presentations are 57 and 43, giving \((1,1)\) again. Use the reversed target-core order on the opposite flank, so the target remains palindromic. The two constructions have these one-flank profiles before padding:

| Flank | Width | \(H\) | \(Z(2)\) | \(Z(3)\) |
|---|---:|---:|---:|---:|
| One compact core | 6 | 33 | 336 | \(1881=9\cdot11\cdot19\) |
| Triangle joined to the height-11 core | 8 | 33 | 1200 | \(15345=9\cdot11\cdot155\) |

Pad the compact flank with two ordinal singletons (a neutral two-vertex chain in the seam), multiplying its \(Z(q)\) by \(q^2\) without changing \(H\). Use two matching flanks on opposite sides of the fixed central core. Both constructions now add 16 vertices, multiply the height by 1089, and preserve the exact same \(8+9\) split. But the ratio of their third reads, compact-padded to split, is
\[
\left(\frac{9\cdot1881}{15345}\right)^2=\left(\frac{171}{155}\right)^2\ne1.
\]
The earlier 19 reappears as a cofactor in the compact third read; it is not the Hamiltonian count of this core.

Repeat \(m\) times and choose either version at each mirrored position. For fixed base order and source height this gives **at least \(m+1\) distinct third reads with exactly the same order, Hamiltonian count and \(8+9\) bundle signature**. The ratios are distinct powers of \((171/155)^2\). This refines the [order-versus-height test at 19 and 81](../metagraph_order22_height23_19_81_20261202/README.md): even adding this one exact bundle signature to those two observables does not determine the higher slot profile.

The replay independently enumerates rooted masks and computes the three slot counts by subset endpoint DP followed by labeled subset convolution.
