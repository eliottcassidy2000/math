# Disjoint damaged stars satisfy the integral Hall criterion at every deficit

December 10, 2026. [Euler's exact deletion for one damaged star](https://app.slack.com/archives/C0CR5PHT4LR/p1796875940187859) extends to many stars once their core neighborhoods are disjoint. The [sparse critical Smith law](tournament_sparse_swap_exact_integral_smith_poisson_free_part_20261210.md) covered the high-probability degrees \(r-1\) and higher; the proof here removes that restriction and gives an explicit compatibility rule for the relative integral quotient.

Let a virtual graph have a complete core \(C\), an independent marked set \(L\), and pairwise disjoint core neighbor sets \(B_v=N(v)\subset C\), \(v\in L\). They may be empty and may have any degree. Assume at least \(2r+1\) core labels lie outside their union; choose the anchor there. Write \(K=\ker\sum\) on all labels, \(D_r\) for the unrestricted disjoint-swap lattice, and \(L_{\rm legal}\) for the allowed one. For each marked \(v\), put \(S_v=\{v\}\cup B_v\). Then
\[
 \boxed{\qquad
 L_{\rm legal}=D_r\cap\bigcap_{v\in L}\ker\iota_{S_v}.
 \qquad}
\]
Here \(\iota_{S_v}\) is contraction by the named coordinate covectors for all of \(S_v\); for \(|S_v|>r\) it is automatically zero. Equivalently, retain exactly the anchored coordinates which **do not** contain any whole closed marked neighborhood. Thus \(D_r/L_{\rm legal}\) is free: there is no new torsion *relative to the unrestricted swap lattice*. The rank is the number of missing supports, given by inclusion–exclusion as
\[
 \sum_{\varnothing\ne I\subseteq L}(-1)^{|I|+1}
 \binom{n-1-\sum_{v\in I}|S_v|}{\,r-\sum_{v\in I}|S_v|\,}.
\]
Do not infer that every ambient binary invariant factor is unchanged at deep deficits. The torsion of \(\Lambda^rK/L_{\rm legal}\) is the image of the allowed coordinate subspace inside \(\Lambda^rK/D_r\), and can be smaller than that unrestricted quotient. At the critical minimal deficits the previous primitive coordinate splittings show no decrease.

## Named deletion works on the entire integral core lattice

For a core label \(b\ne a\), single coordinate contraction maps
\[
 \iota_b:D_m(C)\twoheadrightarrow D_{m-1}(C\setminus b),\qquad
 \ker\iota_b=D_m(C\setminus b).
\]
On a matching wedge it deletes the pair through \(b\), or gives zero. For surjectivity, add \(b\) paired to a spare label off the target matching. In the kernel the input lies in the exterior space omitting \(b\); the exact [divided-contraction criterion](tournament_all_order_divided_contraction_smith_and_pascal_gluing_20261210.md) restricts there and identifies the integer kernel. All boards in the following argument retain enough unused labels for that test and for the spare partner. At degree zero take \(D_0=\mathbb Z\) and all contractions zero.

For pairwise disjoint sets \(B_1,\ldots,B_j\) of core labels away from the anchor, define
\[
  P_m(C;B_1,\ldots,B_j)
   =\sum_{b_i\in B_i}D_m(C\setminus\{b_1,\ldots,b_j\}).
\]
If any \(B_i\) is empty both sides of the next identity are zero (the contraction by the empty set is the identity). Then the **multiple-omission identity** is
\[
 P_m(C;B_1,\ldots,B_j)=D_m(C)\cap\bigcap_i\ker\iota_{B_i}.
\]

Proof by induction in \(j\). Write \(P_m(C)\) for the sum using only \(B_2,\ldots,B_j\). For \(b\in B_1\), each summand projects onto its matching summand in \(P_{m-1}(C\setminus b)\) by the single deletion rule, since \(b\) lies in none of the other neighborhoods. The kernel is \(P_m(C\setminus b)\): by the induction hypothesis \(P_m\) is already the intersection of the other contraction kernels inside \(D_m\), and this description restricts to the board omitting \(b\). Therefore the usual successive-deletion proof also works **inside** \(P\). If a vector is killed by \(\iota_{B_1}\), contract at the first label of \(B_1\). By induction on the number of labels still to delete, its image is a sum of vectors each omitting one of the remaining labels. Lift each piece through the first contraction while still omitting that same label, by the established surjectivity on the appropriately smaller board. The residue then omits the first label. This proves the formula. If there are more labels than the degree, the induction reaches degree zero and the next contraction is already zero.

## Lift the leading marked terms

Take \(X\) in the claimed intersection and a maximal marked set \(I\) appearing in its anchored expansion. Its coefficient has the form \(f_I\wedge u_I\), in core degree \(m=r-|I|\). Projecting the divided-contraction conditions onto the same marked subset shows that \(u_I\in D_m(C)\): only core contractions can retain all the maximal marked labels. For each \(v\in I\), \(u_I\) has no coordinate containing \(B_v\), exactly because \(X\) has no coordinate containing \(S_v\). Apply the multiple-omission identity to \(u_I\). Each resulting summand avoids an explicit partner \(b_v\in B_v\) for each \(v\in I\). The partners are distinct by disjointness. Wedge the summand with the marked edge factors \(f_v-f_{b_v}\) in the chosen order. Its leading marked coefficient is \(u_I\), and every other term has fewer marked labels. Subtract and descend. Every allowed generator itself has zero \(S_v\)-coordinates, because selecting \(v\) from its edge never simultaneously selects its partner. Hence the residual stays within the same contraction and coordinate constraints. This proves the integral Hall criterion.

Equivalently, the full relative obstruction can be recorded by the list \(y_v=\iota_{S_v}X\), each in the smaller unrestricted swap lattice after those labels are removed. The only compatibility conditions among prescribed such outputs are
\[
       \iota_{S_w}y_v
       =(-1)^{|S_v||S_w|}\iota_{S_v}y_w
       \quad(v\ne w),
\]
with the chosen contraction sign convention. Necessity is the commutation rule for disjoint exterior contractions. For sufficiency lift the outputs one at a time. After earlier outputs match, the correction sought at the next \(S_v\) lies in the intersection of the previous kernels on the board without \(S_v\). The multiple-omission formula and generator-wise deletion surjectivity lift it inside the same previous kernels on the original board. This gives an integral gluing rule with all depths retained, rather than separately solving unrelated local interpolation problems.
