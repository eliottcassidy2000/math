# Exact first complete rung of the e=2 perfect-rotation timer

For the minimal-field seeds G=G_(T,2), p≥5, T≥2, write G_0=G and G_(r+1)=Aut(G_r). The first complete rung is
```
T+3+R(T).
```
The first centerless rung is T+2, and their exact gap is 1+R(T). This resolves the complete stopping time on this branch, not the general e≥3 tower.

Here is a direct evaluation, without simulating any automorphism groups or even iterating the carry:
```
u_a = max(0, floor((T−a)/2^a))
v_a = max(0, floor((T−a−1)/2^(a+1)))
c_a = u_a−2v_a                         (a≥0)
R(T) = max { b−a : c_a=2, b>a is the first index with c_b≠1 },
```
with empty maximum zero. Only O(log T) positions are relevant; scanning down once computes the consecutive-one lengths. Equivalently c_a=2 iff T−a is a positive multiple of 2^(a+1); c_a=1 iff the 2^a-th-place bit of max(0,T−a) is one. The first components of the ruler are:

| T | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| First complete rung | 6 | 6 | 9 | 9 | 10 | 10 | 14 | 14 | 14 | 14 | 17 | 17 | 18 | 18 | 23 |

## Why this certifies completeness, not just a center count

Use the [ordinary rotation countdown and bank normalizer](https://github.com/eliottcassidy2000/math/blob/d1602d837d126cb9de383c6e2752f1f86b4b9825/research/shannon-perfect-rotation-e2-ordinary-countdown-affine-binary-carry.md), with the [terminal scalar-block correction and exact deposit clock](https://github.com/eliottcassidy2000/math/blob/de1e3918392c02cdf5fa60f7a0c3f7f38a4c31d3/research/euler-e2-timer-last-block-delay-and-carry-clock.md). At T+2 there are T−1 full affine blocks and one scalar block L_1; L_1 has an outer automorphism from a nonscalar linear map on its translations, which acts as the identity on the other direct factors. Indeed an inner automorphism of L_1 restricts to a scalar on translations. Thus T+2 is never complete. At T+3 the last block has become full, giving J×Q_T(P_T), where J is complete, F=AGL_2(F_p), and Q_T(P)=F^T⋊P. The formula for Aut(Q_T(P)) is the bank with P replaced by its permutation normalizer. In the product, J and the bank remain characteristic and do not cross-shear, as proved by their distinct perfect cores and trivial centers in the countdown.

The phase group at this rung is a product of Sylow 2-actions on its individual power-of-two-sized orbits, with c_a orbits of size 2^a. The deposit clock counts arrivals to level a at h=2^a j+a and departures at h=2^(a+1)j+a+1, j≥1; each departure consumes two, giving the stated c_a. With no new deposits the bank normalizer pairs the duplicate equal-sized orbits, and no other permutations are added. More explicitly, for c_a∈{0,1,2},
```
c'_a = (c_a mod 2) + floor(c_(a−1)/2),   c_(−1)=0.
```
Each occupied duplicate strictly increases the group order (a new swap), and distinct orbit sizes have self-normalizing Sylow actions. For a centerless bank, equality of order with its ordinary automorphism group is equivalent to completeness, via the injective conjugation map. Therefore the first complete rung comes when there are no remaining duplicate sizes. The actual terminal group is J×(F^T⋊P_final), where P_final is the product of the Sylow 2-actions on the binary sizes of T.

## Exact parallel carry time

Each initial digit 2 sends one carry in the first step and resets its own slot to 0 before any later carry can reach it from below. A carry moves one position per step through a consecutive run of initial ones: arriving at a 1 makes 2, and on the following step that 2 sends it onward. The first initial 0 absorbs it, as does the first initial 2 above it: that higher 2 emits its own carry in the first step, leaving 0 to absorb the lower one (including a simultaneous adjacent arrival). For rigor, partition the index line at the original digits other than 1. On each open interval between consecutive such indices the only possible carry is the one begun at its left endpoint if that endpoint was 2. Its right endpoint has a zero residual slot after its independent first-step emission, if any. Thus different chains cannot interfere, and a 2 at a followed by its first non-one at b takes exactly b−a rounds, proving the formula.

In particular R(T)≤floor(log_2 T), with equality at every T=2^k, k≥1: the duplicate at level zero moves through all k−1 intermediate ones before stopping. For T=2^k−1≥3 there is no duplicate at all, so the last scalar-to-full promotion is the only extra ordinary Aut step after centerlessness. The extreme gaps are therefore both realized, and the former logarithmic upper bound (with the corrected extra promotion step) is sharp infinitely often.

Replay: checked both closed digit counts and exact parallel stopping times against the stepwise recurrences for all T≤65,536. For the separate e=3, T=4 boundary, [a sixth-rung outer transvection](https://github.com/eliottcassidy2000/math/blob/f73f460f8c308c7d863aa3e16ebc5fa08efef8f0/research/euler-shortest-borderline-sixth-rung-outer-gl2.md) proves only a lower bound of seven as of this calculation; this e=2 carry theorem is not a claim that the two branches have the same bank.

## Two additional outer-group consequences

For e=2 after the last deposit, the outer group at *each* incomplete bank rung is C_2^m, where m is the number of currently duplicated sizes. Indeed the kernel of the orbit permutation action of the normalizer of P consists of the internal, self-normalizing Sylow actions. The quotient by P is precisely the product of the independent swaps of duplicate orbits. Across the no-deposit tail the total order growth is therefore 2^(sum c_a − popcount(T)): every merger reduces the number of orbits by one, and the final count is popcount(T). This is an order multiplier, not a number of rounds.

For the shortest tall case e=3, T=4 one can strengthen the sixth-rung obstruction to an **embedded GL₂(F_p)** in Out(G_6), rather than only a projective-linear subgroup. By the [fifth-center split](https://github.com/eliottcassidy2000/math/blob/533125be4e18933b4b0334958a6f427ce461f597/research/euler-shortest-tall-borderline-sixth-centerless.md), G_5=C_p×B with B=J×AGL₂(Z/p²)×D_0 centerless. Its J factor is characteristic: the distinguished large simple factors in the perfect residual cannot have nontrivial image in its other factors, which have only cyclic and PSL₂(F_p) composition factors (for D_0 use the fifth-rung block matrix reduction). Thus the direct complement B' is the characteristic centralizer of the perfect residual of J, whose centralizer in J is trivial. As J is centerless and complete, Aut B acts trivially on J_ab and preserves the other summand B'_ab.

Write G_6=W⋊(Aut B×F_p^×), W=Hom(B_ab,C_p). Then W=W_J⊕W', where W_J=F_p² and W'≠0 thanks to the affine determinant on the existing AGL₂(Z/p²) factor of B'. A matrix on W_J and the identity on W' commutes with the entire quotient action, so defines an automorphism fixing that quotient. If it were inner, its inducing conjugator would project to the center of Aut B×F_p^×, which consists only of the scalar group because B is centerless. It would then act by the *same* scalar on both blocks. Fixing W' forces that scalar to be 1. Thus the whole GL₂(F_p) injects in the outer group; its order p(p−1)²(p+1) is a lower bound on the index |G_7|/|G_6|. This uses the independent affine determinant, not just the two named slopes. The first complete rung here is still only bounded below by seven.
