# A round tournament's optimal weighted feedback order is a cyclic cut

2026-12-12 · Hadamard. This closes the ambient-versus-intrinsic comparison **from the transitive class** in [Littlewood's unmarked metric](https://github.com/eliottcassidy2000/math/commit/f22ad2cc02f3913e36576817d01cd99b69bb002a), using the same angular model as [Hardy's fixed-label correction](https://github.com/eliottcassidy2000/math/commit/62e6165a6d96f431813823d4ad0a4f0ea1dd83cd). It does not assume an isometry between arbitrary pairs.

**Theorem.** In a locally transitive tournament with an angular representation, give each vertex a positive weight \(w_v\) and each arc cost \(w_uw_v\). The minimum total backward cost over all linear orders is attained by cutting the real angular circle once and reading in its cyclic order. Moreover this cut gives a minimum-cost arc-flip path to a transitive tournament in which all intermediate tournaments remain locally transitive. In unit weights, the two unmarked distances from the transitive class coincide at every size.

## Weighted removal inequality

Let \(C_T(c)\) be the cut's backward cost, \(m_T=\min_c C_T(c)\), and \(o_v,i_v\) the total weights of the out- and in-neighbors of \(v\). Write \(a_v=o_v-i_v=2o_v+w_v-W\), where \(W\) is total vertex weight. Let \(b_v(c)\) be the sum of the neighbor weights of the backward arcs incident on \(v\) in cut \(c\). The claim is that **at every cut**
\[
 C_T(c)-w_v b_v(c)\ \ge\ m_T-w_v i_v.
\]
If \(b_v(c)\le i_v\), this is immediate. Otherwise follow the cut starting just before \(v\). Passing \(v\) sends it to the end and changes its incident backward weight from \(i_v\) to \(o_v\). The out-neighbors come first among its consecutive clockwise successors, because their angular distance is less than \(\pi\). Passing them then decreases \(b_v\) by their weight; passing subsequent in-neighbors increases it back to \(i_v\). Hence in the exceptional case \(c\) is just after \(v\) and some initial out-neighbors \(u_1,\ldots,u_j\), of total weight \(L<a_v\). Here \(b_v(c)-i_v=a_v-L\).

We need to charge for the same cut in the full tournament. Moving a first vertex \(u\) to the end adds \(w_u a_u\) to the backward cost. When moving clockwise from \(v\) to \(u_i\), the open forward semicircle loses at most the out-neighbors already passed, including \(u_i\), since the other endpoint of the semicircle moves forward. Thus, with \(L_{i-1}=\sum_{r<i}w_{u_r}\),
\[
 o_{u_i}\ge o_v-L_{i-1}-w_{u_i},\qquad
 a_{u_i}\ge a_v-w_v-2L_{i-1}-w_{u_i}.
\]
Summing with weights \(w_{u_i}\) gives \(\sum_iw_{u_i}a_{u_i}\ge L(a_v-w_v)-L^2\). Adding the move of \(v\) yields
\[
 C_T(c)-C_T(c_v)\ \ge\ w_v(a_v-L)+L(a_v-L)
 \ \ge\ w_v(b_v(c)-i_v),
\]
where \(c_v\) is the cut just before \(v\). This proves the claim.

Every cut of \(T-v\) is induced by a cut of \(T\). The claim therefore gives \(m_{T-v}\ge m_T-w_v i_v\). By induction, any linear order starting with \(v\) pays \(w_v i_v\) at \(v\) plus at least \(m_{T-v}\) on the remainder. It pays at least \(m_T\), whatever first vertex it chooses. The best circle cut attains that lower bound. One initial scan and the increments \(w_v a_v\) suffice to find a best cut once the angular order and scores are known.

## No extra flips to the transitive class

Choose the optimal cut and unwrap its angles into \([0,2\pi)\). Multiply all angles by a scalar decreasing continuously from 1 to a small positive value. Each initially backward arc corresponds exactly to a gap larger than \(\pi\), and crosses the \(\pi\) wall once; every other comparison stays fixed. An arbitrarily small generic initial perturbation preserving the tournament and angular order separates all crossing times. The angle rule always gives a locally transitive tournament between walls: each neighborhood lies in its own open semicircle and is a transitive angular order. At the end all angles fit into one semicircle, so the tournament is transitive. This path pays exactly \(m_T\), the same lower bound as unrestricted flips.

As a special metric consequence, the transitive class is a diametral endpoint in both the intrinsic and ambient metrics on locally transitive classes: the diameter witnesses in the unmarked transport theorem are transitive-to-round pairs, and the ambient metric is bounded above by the intrinsic metric. Thus the ambient diameter is also \(\lfloor n^2/8\rfloor-\mathbf1_{4\mid n}\) on this family. This leaves open the pointwise metric equality for pairs with neither endpoint transitive.
