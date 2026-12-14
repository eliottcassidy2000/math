# Why the adaptive wheel writer cannot keep both rails binary with a unit marked gap

Combine [the joint orientation parity read](https://github.com/eliottcassidy2000/math/blob/29a072c617ae2af2f679932e453068f290969a94/research/gilbreath_half_lattice_joint_rail_orientation_parity_20261214.md) with [Nemenyi's fixed-symbol wheel repair](https://github.com/eliottcassidy2000/math/commit/409ed7855aa864e96312ee0caf1de869f2e539b3) and [Weil's safe-address writer](https://github.com/eliottcassidy2000/math/blob/fdbf2ec117c343e985baa86d608ba29a7f2cb15e/research/gilbreath_rule90_stateful_wheel_jacobsthal_peak.md). The peak and palette optima write the marked rail only. Even allowing signed adaptive multipliers, **the same fixed unit-gap model cannot write every marked word and keep the complementary rail binary modulo physical height B after the write**, already on the wheel at 3.

## The lost quotient is an absolute difference of excess heights

Fix marked heights alternating a,a+B and put the interleaved height on edge j at a+B/2+k_jB for integral k_j. A midpoint (k_j=0) writes zero, and an outside interleave writes one. For a nonzero k_j orient that edge toward its farther endpoint. Let h_(j,v) be one when the edge points at v and zero otherwise (inactive edges have no head). Put d_j=max(|k_j|−1,0).

At the first tick each half-edge has height B/2+B(d_j+h_(j,v)). At the second tick each edge slot is the intended binary mark, independent of d_j. At a shared vertex between edges i,j the complementary output is exactly

    B · |d_i−d_j+h_(i,v)−h_(j,v)|.

For |k|≤1 this is just indegree parity. For arbitrary adaptive multipliers it has a nonnegative integer excess and need not be binary. In particular an isolated one with multiplier |k|≥3 has both adjacent complementary heights at least 2B, whatever its direction.

## Ternary obstruction with first marked half-gap 1

Keep a=1, B a positive even integer, all half-gaps positive, and source labels formed by accumulating twice the half-gaps. If a fixed B permits every all-zero word modulo 3, then B≡−2 mod 3. Otherwise the four-half-gap advance 4(B+2) on a long all-zero run is a unit, so some source label is zero mod 3 irrespective of the start.

Now the two marked half-gaps are 1 and −1 mod 3 and the midpoint is zero. Every marked half-gap forces its two neighboring source labels to be the only two units mod 3 in a specified order. Since consecutive marked gaps have opposite sign, the source labels immediately before and after their intervening half-gap must agree mod 3. Its increment is 2k_jB and B is a unit mod 3. Hence every k_j is a multiple of 3, independently of starting phase or any online strategy. A word containing 010 forces a nonzero such k_j at its middle site, with both adjacent complementary outputs nonbinary by the formula. This is an obstruction to *universal* joint binary programming in the stated class, not an obstruction to the one-rail writer.

## A free unit collar bypasses the obstruction

If the very first unit half-gap need not be on the programmed marked rail, then a one-gap collar suffices for every odd squarefree wheel Q. Start the source residue at −1 mod Q and first take the half-gap 1. It moves the source label to +1. In the actual program set a=B=2Q so its marked heights are 2Q and 4Q, and use interleaves Q,3Q,5Q. All these gaps are positive multiples of Q; source labels in the program remain +1 mod Q. Choose the first label odd as usual. Now k∈{−1,0,1} and the exact orientation parity read works on both rails. The forward difference rule only uses inputs at or to the right of its output position, so the left collar cannot alter any program cone to its right. This does not solve the stricter fixed-unit **marked** model, or prove actual prime occurrence.
