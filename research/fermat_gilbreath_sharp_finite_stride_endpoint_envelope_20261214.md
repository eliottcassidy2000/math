# The exact finite-stride cooling error from the two marked flanks

[Hardy's reverse-triangle rail](https://github.com/eliottcassidy2000/math/commit/3140496c8a79dfd8e46a4224110857ade32e26b7) and [Erdős's invariant modulo-four grid](https://github.com/eliottcassidy2000/math/commit/c93d7247965385794568baaef9f89b67d85410f3) bound cooled sites without a pulse-size hypothesis. For the block read between two anchors, the coarse absolute-difference error has an exact local formula at *every* stride, not just a dyadic stride.

Let t>=2, and take the cone of (a,w_1,...,w_(t−1),b). Let D be adjacent absolute difference. In the triangle of the interior word w, record the leftmost and rightmost values at every row, from the top through its apex. Call these length-(t−1) driver words L,R, with sums S_L,S_R. Let F_L(x),F_R(x) be the respective compositions of the folds x -> |x−c| in time order. Then the true apex is |F_L(a)−F_R(b)|, because the interior is independent of the endpoints and feeds each edge in time order.

**Exact fixed-interior envelope.** For a,b>=A>=0, the best uniform additive error in replacing the true apex by |a−b| is
```
max(S_R+F_L(A)−A, S_L+F_R(A)−A).
```
For any nonnegative driver word, F is 1-Lipschitz so F(x)−x is nonincreasing; for x>=S every fold subtracts and F(x)−x=−S. Hence the two endpoint displacements range respectively in [−S_L,F_L(A)−A] and [−S_R,F_R(A)−A]. The reverse triangle inequality proves the bound. To realize its first term, set a=A and take b large enough that F_R(b)=b−S_R>F_L(A); the signed shortfall from b−A is exactly that term. Reflect for the second term. No dominance assumption is needed for the formula, which applies equally to real tapes and to integer tapes with integral guard.

**Sharp universal caps.** If 0<=w_i<=B, the sharp uniform error at A=0 is tB; if *both endpoint heights are at least 2B*, it is exactly (t−2)B. More generally the error is at most max((t−2)B,tB−A); no sharpness is asserted at intermediate guards.

Proof of the last bound: all drivers lie in [0,B]. The two final drivers are a common value d, so |S_L−S_R| <= (t−2)B. On the left flank, either the orbit from A never reflects and ends at A−S_L, or some fold enters [0,B] and all later folds stay there. If a reflection happens no later than the last fold, the input to the last fold lies in [0,B] (also when the last fold is the first reflection). The output is at most max(d,B−d). Thus S_R+F_L(A)−A is at most the larger of S_R−S_L and S_R+max(d,B−d)−A. The latter is at most (t−2)B+d+max(d,B−d)−A <= tB−A. Swap flanks for the other term.

Sharp example: w=(0,...,0,B). Then R=(B,...,B) and L=(0,...,0,B). At A=0 the exact error is tB. At any A>=2B it is (t−2)B. Piecewise linear low-interior *upper* bounds cannot in general replace the exact envelope for intermediate guards; in particular t=5, B=4, A=3 and w=(4,0,0,1) already gives error 15, greater than the 14 suggested by interpolating the simple one-impulse witnesses.

**One-sided sharpness.** For fixed w and guard A, the largest upward error is sup_(x>=A) |F_L(x)−F_R(x)|: lowering the larger endpoint to the smaller changes the folded distance by at most the gap removed. The diagonal itself attains any such value. Universally the upward error is at most (t−2)B for all A>=0. Before the common final fold, the two rays from x after t−2 steps both lie in [max(0,x−(t−2)B), max(x,B)], of width at most (t−2)B for t>=3. The final shared fold is a contraction. At t=2 the rays are identical. The one-impulse interior and equal sufficiently high endpoints attain the upward bound. Thus for unguarded endpoints the sharp signed bracket is [−tB,(t−2)B].

**Signed marked regime.** If a>=S_L and b>=S_R, the exact apex is |a−b−(S_L−S_R)|. The common final driver cancels before the absolute value. This also explains why a uniform cap on the unsigned cold cells does not recover the winner: one still needs the sign of the measured endpoint gap after this signed debt correction.

Replay: 184,800 guarded cones and exact envelope witnesses, plus 15,400 checks of the two global sharp endpoints. This is one-block dynamics. It makes no assertion that a real prime tape has this capped interior on every block, that a cap survives under repeated arbitrary-stride coarse graining, or that the prime-3 wall cools.