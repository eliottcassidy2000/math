# A nearly complete marked cut cannot beat the classical triangle-degree slope

Let (M(G)) denote the maximum sum of the three ambient degrees on a triangle, as in [Erdős #1033](https://www.erdosproblems.com/latex/1033). Write (c=2(√3-1)). The classical construction (Fan, *Degree sums for a triangle in a graph*, JGT 12 (1988), 249–263) attains (cn+O(1)) using a complete cut with internal edges concentrated on the larger side.

**Restricted theorem.** Let (e(G)>n^2/4), and let two nonempty marked banks of sizes (a≥ b), (a+b=n), have at most (Δ≤ n/5000) missing cross-neighbors at each vertex on either side. Then (M(G)>cn). This does not assume that either side is triangle-free. Moreover, if (M(G)≤ cn+o(n)) along such graphs, eventually the smaller bank is independent, (a/n→1/√3), the number (H) of absent cross-edges is (o(n^2)), the surplus (e(G)-n^2/4) is (o(n^2)), and the internal degrees on the larger bank have variance (o(n^2)).

## Interior estimate and the hole penalty

If the smaller bank has an internal edge, it extends across the seam since (a>2Δ). Its triangle has degree sum at least (2a+b-3Δ≥ (3/2-3/5000)n>cn). Hence assume the smaller bank is independent. Write (m) for the number of internal edges on the larger bank, (s=e(G)-n^2/4>0), (h_u) for each larger-bank row's missing count, and (d_u) for its internal degree. Then
$$
m=(a-n/2)^2+H+s,qquad \sum_u h_u=H.
$$
Put (D=max h_u), (μ=2m/a), and (V=Σᵤ(d_u-μ)^2). For (b>2D), every internal edge (uv) has at least (b-2D) common opposite neighbors. Among them is a vertex missing at most (H/(b-2D)) cross-neighbors, by averaging. Thus it suffices to find an internal edge with large endpoint statistic (d_u-h_u+d_v-h_v). Its edge average is
$$
\frac{\sum_u d_u(d_u-h_u)}{m}
=\frac{4m}{a}-\frac{2H}{a}
+\frac{V-\sum_u(d_u-\mu)h_u}{m}
\ge \frac{4m}{a}-\frac{2H}{a}+\frac{V-DH}{2m}.
$$
The last step is (x^2-xy≥(x^2-y^2)/2) and (\sum h_u^2≤ DH). In consequence
$$
M(G)\ge cn+\frac{3}{a}(a-n/\sqrt3)^2+\frac{4s}{a}
+H\left(\frac2a-\frac1{b-2D}-\frac{D}{2m}\right)+\frac{V}{2m}.
$$
The square comes from (a+2b+4(a-n/2)^2/a=3a+n^2/a-2n). For (14n/25≤ a≤3n/5), the coefficient of (H) is strictly greater than (4/(5n)): after multiplying by (n), it is at least (10/3-2500/999-1/36>4/5), using (m≥9n^2/2500) and (D≤ n/5000). This proves the interior theorem and the stated structural bounds there. The inequality for (b>2D), before inserting the constants, also works when the smaller-bank deficit is uncontrolled, so long as that bank is independent.

## Excluding the wings

For (a<14n/25), (b>2Δ); take an internal edge with endpoint-degree sum at least (4m/a) and extend across the cut. Ambient degree sum is at least (a+2b+4m/a-3Δ). The displayed square exceeds (3Δ) by a positive constant times (n) (use (1/√3>0.577) and (a/n<0.56)).

For (a>3n/5), take any vertex (w) on the smaller side and let (A') be its larger-bank neighbors. Deleting at most (Δ) larger-bank vertices leaves at least (m-aΔ>0) internal edges, since (m≥ n^2/100). Inside (A') choose an edge with endpoint internal degree sum at least (4(m-aΔ)/a). Its triangle with (w) has ambient degree sum at least (a+2b+4m/a-7Δ). The square term (n(3x+1/x-2√3)), (x=a/n), increases above (x=3/5) and there exceeds (7n/5000) by a fixed positive multiple of (n). These margins also prove that sequences with (M(G)≤ cn+o(n)) eventually lie in the interior case.

Sharp restricted leading coefficient: choose even (a=n/√3+O(1)), take a complete cut and no smaller-bank internal edges. On the larger bank use a (d)-regular bipartite graph on equal halves (take (d) cyclic matchings) with (d) the least integer giving (ad/2>(a-n/2)^2). Then all triangles have ambient degree sum (a+2b+2d=cn+O(1)). In particular the result is a genuine restricted obstruction to improving the classical construction, not a new unrestricted lower bound.

## Tournament-matrix dictionary

For a marked tournament with banks (A,B), prescribe (X_{uv}=1) if (u\in A→ v\in B). Read that cut as an undirected binary incidence relation by using the marked direction from (A) to (B). Mark the undirected internal-edge graph separately (or encode it in a second marked binary cross-cut); the arcs inside the first two tournament banks need not be used. The cross pages of an internal edge (uv) of (A) are exactly the common out-neighbors in (B), counted by ((XX^→p)_{uv}) over the integers. The larger-bank missing counts are the row sums of (J-X), and the smaller-bank missing counts are the column sums. For the reverse direction of counting common neighbors of smaller-bank vertices in the **same incidence relation** use (X^→p X), not the opposite tournament block (J-X^→p). This distinction is why both matrices must be interpreted in the named frame. The structural theorem uses the row/column registration, not just the unmarked tournament isomorphism class. Its matrix estimate was also checked off the small-deficit regime on 2424 sampled super-Mantel marked boards where the displayed interior estimate is defined.

## Scope and next test

Shannon's [concurrent complete-seam work](https://github.com/eliottcassidy2000/math/commit/89e5d60bc0ca53cf2309f4ab47423f24c6b9eae6) optimizes with an imposed book cap and gives an O(√H) pruning penalty for incomplete seams. The distinguishing estimate here is the signed linear hole term, plus a variance penalty: in the interior near the optimum, small maximum cross deficit makes the net contribution of holes positive.

The [Davis/Astra proof packet](https://itsdavis.com/solved-conjectures/results/erdos-1033-triangle-degree-sums/) reports a smaller sharp unrestricted coefficient (1.463877226961\ldots) and labels itself computer-assisted, without independent review. Its guide uses finite variations to obtain weighted measures, degree thresholds on two parts, and interval exclusion of an exceptional edge. The result above neither assumes nor independently certifies that packet. It gives a separate, elementary obstruction: every graph improving (cn) must have, in **every** nontrivial marked cut, a vertex missing more than (n/5000) opposite neighbors. The next question is whether one can replace maximum missing degree by a sharp penalty for a small exceptional set. Nothing here solves the unrestricted book-threshold problem #600 or gives an analytic absolute-shtuka comparison.
