# Arbitrarily ordered register resets at the sharp canonical seam height

Euler's [blind-reset quotient](https://github.com/eliottcassidy2000/math/blob/d40e6312279e3c5258d916e6055e36fa5c8d10cd/research/euler-seam-blind-reset-exact-quotient.md) identifies each truncation as a quotient of the canonical read bank. The [height optimum](https://github.com/eliottcassidy2000/math/blob/a34e1a4f14ad88fd019d40ae123276ecec74331d/research/automorphism-tower-seam-exact-capacity-and-optimal-counter-heights.md) for prescribed positive Smith lengths has maximum height 2S−M, where S is their sum and M their maximum. The old construction puts the largest register at the beginning. This is not a necessary ordering.

## Theorem
Given **any ordered list** of positive integer lengths (l_1,...,l_k), choose an index m with l_m=M. There is an optimal Pareto staircase whose reset quotient at each integer B is the product of independent initial segments of these registers, in exactly the specified order. The whole reset filtration is explicit, not merely a list of group orders.

Set E=S−M, T_0=E, T_i=E+sum_{j≤i} l_j. Start e_1=E and decrease e_i by l_i at step i→i+1 if i<m, by l_{i+1} otherwise. Then e_k=0, all e_i decrease strictly and T_i increase strictly. Put H_i=T_i+e_i. For i≥m the H_i are all T_k=2S−M. For i<m, H_{i+1}−H_i=l_{i+1}−l_i. The rescaled coordinates w_i=p^{e_i}q_i lie modulo p^{H_i}, obey the zero pins 2e_i and adjacent congruences modulo p^{W_i}, W_i=T_i+e_{i+1}. Adjacent congruences imply all pairwise ones by the monotonicity of T and e.

Define x_i modulo p^{l_i}. For i≤m use w_i=p^{H_i−l_i}x_i; for i>m use w_i=w_{i−1}+p^{H_i−l_i}x_i modulo p^{H_i}. These are independent coordinates:
* At i=1 the exponent H_1−l_1 is exactly 2E.
* For i<m, W_i=H_i−l_i=H_{i+1}−l_{i+1}. The preceding w_i automatically vanishes at this overlap, and the next rail is a fresh cyclic register.
* For i≥m, W_i=H_i−l_{i+1}. A new increment in the common precision H_i=H_{i+1} gives a free new coordinate. All later zero pins are weaker because e decreases.
Conversely the pins and adjacent congruences impose precisely these choices, so this is an additive isomorphism and has the claimed optimal height.

## Exact reset calendar
Write c_i(B)=max(0,min(l_i,B−T_{i−1})). The kernel of the capped read is exactly the condition x_i=0 modulo p^{c_i(B)} for every i. On the independent prefix this follows by dividing w_i by p^{e_i}: q_i=p^{T_{i−1}}x_i. On the cumulative suffix, the required precisions min(H_i,B+e_i) decrease with i, since H_i is constant and e decreases. Thus a preceding coordinate that vanishes at its own precision also vanishes at the next; subtracting it isolates the increment. Again its exponent after division by p^{e_i} is T_{i−1}. This proves both directions inductively.

Consequently the quotient is ∏ C_(p^{c_i(B)}) and the kernel is ∏ C_(p^{l_i−c_i(B)}). **All k+1 boundary cuts E,T_1,...,T_k split, and no other cut between E and T_k splits.** At a strict interior cut one cyclic factor is split into two positive lengths. The sum of the minimal generator counts of kernel and quotient then exceeds that of the original bank by one, excluding a split exact sequence. The other cuts are literally independent factors. The partial cyclic extension is the standard cyclic extension class, of order p^min(c_i,l_i−c_i) in Ext^1(C_(p^{c_i}),C_(p^{l_i−c_i})).

Example: prescribed order (2,5,3) has S=10,M=5,E=5, T=(7,12,15), e=(5,3,0), H=(12,15,15). The first two coordinates have independent leading terms; the last inherits the second. Reset boundaries are 5,7,12,15. Thus the longest register can be in the middle without any extra height or unwanted mixing. This makes zero-tests of *named* independent registers available at chosen block boundaries, not merely tests of total digit count.

## Connections and scope
* Recamán's occupied history calls for distinct adjacent blocks rather than recovering a visited set from its maximum. Here the named block ordering is realized without paying more height, and a partial reset has a precise residual extension.
* Ferrers/Zeckendorf carries: before the distinguished maximum the staircase abandons the old block at an overlap where it is already zero; after it, a common precision carries the prefix additively. This is a two-mode reversible register comparable to the marked residue-tree precision in the atlas A03.
* Tournament perspective and matrix halves (atlas B01/B06): the overlap cannot be replaced by just the group order. Adjacent directed seams reconstruct every distant one, and the single-cut mixed extension explains why a partial register cannot be separated by another unmarked perspective.
* Mac Lane coherence versus cost (A06): the breakpoint maps are compatible and optimal in height, but the partial cuts are genuinely nonsplit even though the quotient maps compose.

A V8 direct check of all 120 ordered length lists with 1≤k≤4 and lengths 1..3, p=3, up to 200 addresses per list, confirmed 288,697 individual reset tests, as well as the original pair congruences. The theorem is an algebraic compiler **readout** variation; it does not establish a pure iterated Aut simulation, nor that the reset can be effected by ordinary Aut. The next exact transfer is a characteristic group family whose automorphism map induces this boundary reset without an external selector.
