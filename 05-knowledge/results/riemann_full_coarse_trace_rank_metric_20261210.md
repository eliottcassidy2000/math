# Field multiplication gives a larger automatic trace-zero range

**PROVED** for the [full nontriangular coarse chart](absolute_shtuka_full_nontriangular_matrix_chart_20261210.md), in the two-layer setting. This improves the earlier automatic bound $d+t\le r$ to two separate bounds: $d\le r$ and fewer than $r$ independent trace constraints.

Let $R$ be the detector difference span, of dimension $d$, and let $D_1,\ldots,D_r$ be its generator differences, each landing in $R$. The fixed subspace is their common kernel. A coarse marking $f:R\hookrightarrow\mathbf F_2^r$ is valid for the trace test exactly when the linear functional
$$
T_f(y)=\sum_{i=1}^r (f(D_i y))_i
$$
is identically zero on the **whole** detector. Write $t_{\rm eff}$ for the rank of the linear map $f\mapsto T_f$ on $\operatorname{Hom}(R,\mathbf F_2^r)$. This is at most the detector's moving quotient dimension.

**The finite-field shortcut.** Identify the coarse row space with the additive group of $\mathbf F_{2^r}$, using any fixed binary basis to read the trace coordinates. Pick any binary embedding $j:R\hookrightarrow\mathbf F_{2^r}$, possible if $d\le r$. Test only
$$
f_\alpha(v)=\alpha\,j(v),\qquad \alpha\in\mathbf F_{2^r}.
$$
Every nonzero $\alpha$ gives an injection. The equations $T_{f_\alpha}=0$ are homogeneous binary equations on the $r$ bits of $\alpha$, of rank at most $t_{\rm eff}$. If $t_{\rm eff}<r$, their kernel contains a nonzero scalar. This is constructive: write the trace equations on a binary field basis and take a nonzero kernel vector. The marking need not preserve or induce any multiplication on the detector; the field is just an auxiliary linear family of injections on the row space.

As in the full-chart note, if the number of fixed directions outside $R$ fits its protected character space then the whole two-layer detector glues without adding rational rank. The trace conclusion is on every input, not just selected source lifts, so the false-frame exclusion is unchanged. In particular the new sufficient range allows $d=r$ and $t=r-1$; the previous union bound does not cover that range.

**Sharp threshold for abstract two-layer data.** Let $R=\mathbf F_2 v$, let the top have basis $y_1,\ldots,y_r$, and define $D_i y_j=\delta_{ij}v$ and $D_i v=0$. All products $D_iD_j$ vanish, so the operators $1+D_i$ define a binary elementary-abelian action. They give $r$ independent trace equations: evaluating on $y_i$ forces coordinate $i$ of $f(v)$ to vanish. No injection survives. This is an obstruction for the abstract trace system, not an assertion of a lift to a particular integral detector.

The transferred mechanism is from rank-metric linear algebra: instead of asking whether generic matrices survive the trace conditions, restrict to a linear pencil where rank drops only at zero. Its payoff here is keeping the full marked difference data even when the row budget is saturated.
