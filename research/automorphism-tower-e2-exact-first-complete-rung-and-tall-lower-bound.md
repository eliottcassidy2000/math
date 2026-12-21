# Exact first complete rung for every e=2 timer; obstruction at the shortest tall sixth rung

The [e=2 countdown](shannon-perfect-rotation-e2-ordinary-countdown-affine-binary-carry.md) and [last-block correction](euler-e2-timer-last-block-delay-and-carry-clock.md) give first centerless rung T+2, p≥5, T≥2. Here is the exact first **complete** rung. We also distinguish the separate shortest tall case e=3,T=4, whose sixth rung is centerless but not complete.

## Exact completion clock at e=2
After the final non-full scalar affine block upgrades at rung T+3 the bank has T full affine blocks and phase group P_T. It evolves by the no-arrival binary carry; the bank is complete exactly when its 2-power orbit sizes are distinct, because the normalizer formula identifies all remaining outer permutations. The persistent companion J is complete and characteristic. Before T+3 the group is either not centerless or contains the last distinct scalar block L_1 with nontrivial outer linear action.

Let r_a=T mod 2^(a+1). Define
```
R(T)=max({a−r_a+1 : 2^(a+1)≤T and r_a≤a} ∪ {0}).
first complete rung = T+3+R(T).
```
Proof. By Euler's deposit clock the number of size-2^a carries already performed is A_(a+1)=max(0,floor((T−a−1)/2^(a+1))). The final binary representation needs floor(T/2^(a+1)) such carries. Their difference is zero or one, equal to one exactly when 2^(a+1)≤T and r_a≤a. Thus every unfinished scale needs one last carry at most. The current count c_a=A_a−2A_(a+1), with A_0=T and A_a=max(0,floor((T−a)/2^a)). On an unfinished scale:
* if r_a=a then c_a=2, so that carry fires in the first no-arrival round;
* if r_a<a then c_a=1, so it waits for the preceding unfinished carry before firing in the next round.
For each j from r_a to a, T mod 2^(j+1)=r_a (since 2^(j+1)>r_a), each of those scales is unfinished, and the scale r_a starts with two blocks. The last carry at a therefore occurs at round a−r_a+1. Taking the maximum gives the exact stopping round, including R=0 when no duplicate orbit remains. Larger rounds cannot be necessary because every unfinished carry has now occurred.

Examples: T=2→rung 6, T=3→6, T=4→9, T=5→9, T=6→10, T=7→10, T=8→14. The upper bound T+3+floor(log₂ T) is sharp exactly at powers of two: equality requires a=floor(log₂T)−1 and r_a=0, which in that range means T is a power of two. The formula agrees with all 100,000 deposit counts tested by direct synchronous carry replay.

## Shortest tall borderline e=3,T=4: sixth is not complete
The [fifth-center seam](euler-borderline-fifth-center-seam-determinant.md) splits off C_p at s=2, and [the sixth-centerless result](https://github.com/eliottcassidy2000/math/blob/533125be4e18933b4b0334958a6f427ce461f597/research/euler-shortest-tall-borderline-sixth-centerless.md) gives sixth rung as the first centerless one. Its actual structure is not yet complete.

Indeed write the fifth group C_p×J×R with J the original complete ramp companion and R centerless (the center split leaves the rest centerless). The perfect simple core I of J is characteristic and its type does not occur among the other factors, whose composition factors at this stage come from cyclic groups, PSL₂(F_p) and p-groups. Therefore J is characteristic in the centerless product J×R: centralizing R characterizes J, and R=C_(J×R)(I). Consequently Aut(J×R)=J×Aut R. By the central cyclic-factor shear formula, the sixth group is
```
(V_J ⊕ V_R) ⋊ (U(p) × J × Aut R),
V_J=Hom(J_ab,C_p) ≅ F_p², V_R=Hom(R_ab,C_p).
```
On V_J the only action is scalar multiplication by U(p): J is complete and acts trivially on its abelianization, and Aut R acts on the other shore only. Every non-scalar GL₂(F_p) map on V_J, identity on V_R and on all quotient factors, thus extends to an automorphism of the whole sixth ordinary group. It is outer because inner conjugation acts on V_J only by scalars. Hence the first complete rung is **at least seven**. This is a certificate of noncompletion, not an exact first-complete result for this tall boundary.

The Pythagorean tetrahedral mark once again matters: the fifth split scalar is erased at the sixth step, but the two named slope vectors survive as a literal 2D linear plane whose non-scalar transformations are still outer. The ordinary e=2 completion clock and this tall obstruction both distinguish a first-hit centerless condition from a completed normalizer condition.
