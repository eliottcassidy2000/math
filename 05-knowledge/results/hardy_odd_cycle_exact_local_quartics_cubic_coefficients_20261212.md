# Exact near-balanced missing-edge envelopes for odd cycles through 19

For a graph equipped with a homomorphism to the odd cycle \(C_m\), measure missing edges relative to the complete blow-up on its specified fibers, as a fraction of \(N^2\). Require at least \(bN^2\) deletions to become bipartite, with \(b=(1-\epsilon)/m^2\). In the limit \(N\to\infty\) first, the exact upper envelope for sufficiently small positive \(\epsilon\) is
\[
 2uv+v^2-3b,\qquad
 v=\tfrac12\big(1-ru-(r-1)b/u\big),\qquad r=(m-1)/2 ,
\]
where \(u\) is the root near \(1/m\) of
\[
 2\big(u-ru^2-(r-1)b\big)u^2
 =
 \big(u-(r-2)u^2-(r-1)b\big)\big(ru^2-(r-1)b\big).
\]
This is unconditional for \(m=5,7,9,11,13,15,17,19\), using [Nemenyi's exact rational support certificates](https://github.com/eliottcassidy2000/math/blob/e3e67959f53301d895a4c4ba946bb32105f173c9/05-knowledge/results/nemenyi_odd_cycle_missing_edge_sharp_coefficients_beyond_pentagon_20261212.md). In particular the cubic term at these lengths is
\[
 \frac{\epsilon}{m}+
 \frac{(m-3)^2}{4m(4m-9)}\epsilon^2+
 \frac{3(m-3)^3(5m-9)}{8m(4m-9)^3}\epsilon^3+
 O_m(\epsilon^4).
\]
At \(m=5\) it recovers \(48/6655\), consistent with the independent [pentagon quartic](https://github.com/eliottcassidy2000/math/blob/76e79ba6d55d2cc5b28d408b986166bb01e5dce7/05-knowledge/results/erdos23_pentagon_exact_near_extremal_quartic_erdos_20261212.md) and [global pentagon envelope](https://github.com/eliottcassidy2000/math/blob/4c1309d909849c50c6529e7b7f5b209539763fa0/05-knowledge/results/heraclitus_erdos23_pentagon_global_missing_edge_envelope_20261212.md). For general odd \(m\ge5\) the same analytic branch is a feasible lower bound and a strict local maximizer near its marked support; the global claim follows whenever the consecutive-triple support is uniquely optimal up to rotation in the limiting quadratic. No whole-threshold claim for \(m\ge7\), or unrestricted Erdős #23 claim.

## Strict support pinning

Let \(x\) denote the fiber masses and write \(x_i=1/m+\epsilon y_i\), with \(\sum y_i=0\). From the necessary capacities \(x_ix_{i+1}\ge b\), adjacent AM–GM and a matching on the remaining vertices bound \(y=O_m(1)\), as in Nemenyi's reduction. The exact scaled slacks are
\[
 s_i=m(x_ix_{i+1}-b)/\epsilon
     = y_i+y_{i+1}+1/m + m\epsilon y_i y_{i+1}.
\]
Put \(d_i=s_i/\sum s_j\). Since \(\sum s_i=1+m\epsilon\sum y_i y_{i+1}\), the denominator is positive. At \(\epsilon=0\) this is the affine bijection \(y\mapsto (I+S)y+\mathbf1/m\) from the mass hyperplane to the simplex hyperplane; \(I+S\) is invertible for odd \(m\). Near each limiting optimizer the inverse stays analytic by the implicit function theorem. Local feasibility is exactly \(d\) in the simplex. The capacity objective is \(1/m+\epsilon^2 Q(y)\) with \(Q(y)=\sum y_i y_{i+1}\). In these coordinates its scaled version is analytic and at zero \(4Q=d^TH_m d-1/m\), with the circulant matrix from Nemenyi's note.

Set \(D=4m-9\), \(A=m-2\), \(B=2m-5\) and \(d_*=(A,B,A,0,\ldots)/D\). Direct substitution in \(H_m\) gives \((H_m d_*)_i=A/D\) on \(0,1,2\), and off that support
\[
 D\big(A/D-(H_m d_*)_i\big)
 =\begin{cases}2i-4,&i\text{ odd},\\2(m-i),&i\text{ even}.\end{cases}
\]
All gaps are strict. If an optimizer sufficiently near \(d_*\) had a positive coordinate outside that support, transferring a little of its mass to coordinate 1 would increase the scaled objective, by continuity of the derivatives. Thus every other slack is *exactly zero*, not just negligible to first order. On the support tangent space the reflection-even and odd basis vectors \((1,-2,1),(1,0,-1)\) are orthogonal for this quadratic, with values \(-4D,-4\). This proves strict local maximality and persistence. Compactness of bounded \(y\) and uniqueness in the limiting quadratic force all global maximizers into these neighborhoods at the certified lengths.

## Scalar branch, cubic, and attainment

The \(m-3\) binding edges form one even-length path from fiber 3 to fiber 0. Its masses alternate \(u,b/u\), with \(r\) copies of \(u\) and \(r-1\) of \(b/u\). The two remaining internal masses \(x_1,x_2\) have a fixed sum \(2v\); among them the slack sum increases with their product, so they are equal at the optimum. All three unbound constraints remain strict near the candidate because \(A,B>0\). The total capacity minus \(mb\) is consequently \(2uv+v^2-3b\); differentiate in \(u\) to obtain the displayed quartic. Its objective's second derivative at \((u,b)=(1/m,1/m^2)\) is \(-D/2\), so the root is uniquely analytic there.

For the cubic, put \(X=mu\), \(V=mv\). The linear coefficient of \(X\) is \(U=-3(m-3)/(2D)\), from the two limiting neighboring slacks. Replacing \(X\) by \(1+U\epsilon\) changes the optimized value by only \(O_m(\epsilon^4)\), since it differs from the stationary root by \(O_m(\epsilon^2)\). Now \(V=1+V_1\epsilon+V_2\epsilon^2+V_3\epsilon^3+\cdots\), where \(V_1=(r-1-U)/2,\ V_2=-(r-1)U(U+1)/2,\ V_3=-UV_2\). The cubic coefficient of \(2XV+V^2-3(1-\epsilon)\) is \(2(V_1-U)V_2\). Dividing by \(m^2\) gives the claimed rational coefficient.

For attainment in simple graphs, at fixed \(\epsilon>0\) blend the optimal mass vector a vanishingly small amount toward the balanced vector to make all capacities strictly above \(b\): along this segment the log of every capacity is concave, and the balanced endpoint strictly exceeds \(b\). Then realize pair weights \(b+\delta\) for \(\delta>0\) arbitrarily small, using independent edges of constant density on each adjacent fiber pair. The cut objective is separately affine in every fiber split, so its minimum is at a corner; the odd cycle forces an uncut pair at every corner and permits exactly one. Uniform concentration over cuts lets the graph's bipartization be at least \(bN^2\) as \(N\to\infty\). Send the blend and \(\delta\) to zero afterward. Conversely, deleting all edges of any one pair bipartizes, so every eligible graph must have at least \(bN^2\) edges per pair. This proves the exact asymptotic envelope.

The strict derivative gaps were replayed at 62,997 coordinates across all odd \(m=5,\ldots,501\), and the cubic simplification at those 249 orders in integer arithmetic; these are redundant checks of the identities, not global maximization certificates beyond 19.
