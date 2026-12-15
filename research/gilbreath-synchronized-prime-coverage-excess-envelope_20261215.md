# Synchronized Gilbreath coverage has a contiguous excess-cost envelope

**PROVED, conditional on the named odd three-loss plateau.** The [matching tariff](https://github.com/eliottcassidy2000/each-problem/blob/587e09ce7ba8485c05542ccdeae9fb0bc5de04a9/gilbreath/synchronized-pair-repair-covering-tariff.md) charges the number of repair pairs needed to see actual prime classes. Tracking the *cumulative* excess and retaining both endpoints and intermediates gives a different, directly additive charge. A full-class chunk at the synchronized wheel 15,015 needs at least **7,501 units of excess quotient cost** above its minimum pair baseline. No finite endpoint improvement or general Gilbreath proof is asserted.

Take the consecutive half-gaps 1+Ht_i, t_i≥0, split into M disjoint pairs. Let W be the odd wheel, H≡−2 mod W, and use normalized endpoint x_j=P_j/2 mod W. Define S_i=Σ_(j<i)(t_(2j)+t_(2j+1)−1), with S_0=0 and S_M=S. These marks are nondecreasing since two neighboring twin gaps are impossible in this prime range. Write the lifted offset from the initial residue on the integer line as
```
Y_(2i)   = 2 S_i,
Y_(2i+1) = 2(S_i+t_(2i))−1.
```
The true normalized residue is x_0−Y_j mod W: each physical step has normalized displacement 1+Ht_j≡1−2t_j. The endpoint marks lie in [0,2S]. For each intermediate, 0≤t_(2i)≤1+S_(i+1)−S_i, so all intermediate marks lie in [−1,2S+1]. Therefore *every* visited prime residue lies in the same consecutive cyclic residue arc of length at most 2S+3. This does not sort, delete, or rearrange prime labels. The [repair-coordinate endpoint tariff](https://github.com/eliottcassidy2000/math/blob/989f14196ddac1b40c47c1ce23725a81a3f00817/research/gilbreath-three-loss-repair-coordinate-unit-density-floor.md) bounds the number of distinct endpoints; the interlaced offsets above additionally constrain where their intermediate labels can occur.

Let A_W(V) be the length in residue slots of the shortest cyclic interval containing V unit classes. The exact envelope test is
```
S ≥ max(0, ceil((A_W(V)−3)/2))
```
whenever the block actually sees at least V distinct unit classes. If V=φ(W), then A_W(V)=W−J_W, where J_W is the longest circular nonunit run. This tests coverage of the envelope, not sufficiency of a specific pair walk. In particular for W=15,015 the nonunit run maximum is 10; the combinatorial scan for partial coverage gives:
```
V        720   1440   2880    4320    5760
A_W(V)  1864   3742   7493   11249   15005
S≥       931   1870   3745    5623    7501
```
At W=255,255, the maximum nonunit run is 12, so full coverage costs at least 127,620 excess units. To replay, list the sorted units a_i, append the same list shifted by W, and minimize a_(i+V−1)−a_i+1 over one period of starting indices. This is a marked interval calculation rather than an independent per-prime count; compare the atlas's [curvature-and-duality warning](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md) that different local models need not retain the same geometric marks.

**Actual-prime transfer.** The published [full-class short-interval construction](https://github.com/eliottcassidy2000/each-problem/blob/587e09ce7ba8485c05542ccdeae9fb0bc5de04a9/gilbreath/synchronized-pair-repair-covering-tariff.md) gives K disjoint pair-aligned full-visit chunks in sufficiently late intervals for a fixed wheel. The lower bound adds to at least K·ceil((W−J_W−3)/2) total excess (and hence at least 2H times that much extra physical prime span), while the repair-number lower bound still applies separately. Fixed-wheel coverage does not supply explicit short-interval constants for the present finite location fences, and a walk covering all labels need not attain this envelope bound.
