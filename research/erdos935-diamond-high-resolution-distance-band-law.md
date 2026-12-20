# Exact high-resolution information loss for diamond distance bands

The [finite-band read](https://github.com/eliottcassidy2000/math/commit/36eae186900685d75c1b21c78b041ee1a1fa74f0) monotonically approaches the [full edge coefficient](https://github.com/eliottcassidy2000/math/commit/d1a454bbce97ed233c8506c5d63302b3871d4fad). After the large-horizon limit, there is a sharp rate and an explicit allocation law for this family of reads. This concerns \(M\) consecutive named bands covering \([0,L]\), with one outside bucket and \(L\) chosen freely. It does not assume the optimum for arbitrary nonconsecutive readouts is the same.

Write \(R_v(t)=R(vt)\), \(d\mu(t)=2t\,dt\), and
\[
 J(f)=\mathbb E_\mu[f\log(f/\mathbb E_\mu f)],\qquad
 A(v)=\mathbb E_\mu\frac{(\partial_v R_v)^2}{R_v}
     -\frac{(\mathbb E_\mu\partial_v R_v)^2}{\mathbb E_\mu R_v}.
\]
If \(C_M\) is the best leading coefficient read by such a bank and \(C_\infty=2\int_0^\infty J(R_v)\,dv\), then
\[
 C_\infty-C_M\ \sim\ \frac1{12M^2}
 \left(\int_0^\infty A(v)^{1/3}\,dv\right)^3 .
\]
Near-optimal band boundaries are equal increments of the cumulative \(A^{1/3}\) metric, truncated at an outer horizon such as \(L=M^{5/2}\). In particular \(A(v)\asymp(1+v)^{-4}\); an equal physical mesh is not the allocation achieving this formula.

## Local loss and its correct metric

For a band \(I=[v,v+\Delta]\), write \(\bar R_I=\Delta^{-1}\int_I R_u\,du\). Its information loss is \(2[\int_I J(R_u)\,du-\Delta J(\bar R_I)]\), nonnegative by log-sum convexity. The Hessian of \(J\) at \(f\) in direction \(h\) is
\(\mathbb E[h^2/f]-(\mathbb E h)^2/\mathbb E f\). Thus the relevant metric is \(A(v)\); the second subtraction removes the information from the pooled band probability. It is positive because equality in the weighted Cauchy inequality would make \(\partial_v R_v/R_v\) constant in \(t\), whereas that function tends to zero at \(t=0\) and is positive at \(t>0\).

For large \(v\), substitution \(w=vt\) gives
\[
 v^4 A(v)\longrightarrow 2\int_0^\infty w^3 R'(w)^2/R(w)\,dw>0 .
\]
The subtracted term is \(O(v^{-6})\). Positivity and continuity control the rest of the line. Since \(R\) is bounded below by \(R(0)>0\), with bounded and exponentially decaying first and second derivatives at infinity, uniformly for \(\Delta/(1+v)\) small one has
\[
 2\bigl[\textstyle\int_I J(R_u)\,du-\Delta J(\bar R_I)\bigr]
 =\frac{A(v)\Delta^3}{12}\left(1+O(\Delta/(1+v))\right).
\]
For detail: \(\|R_v'\|_\infty=O((1+v)^{-1})\), \(\|R_v'\|_2=O((1+v)^{-2})\), and \(\|R_v''\|_2=O((1+v)^{-3})\), where derivatives are in \(v\). Taylor-expand \(R_u\) in \(L^2(\mu)\) and \(J\) to second order; the latter's third-order error is bounded by a constant times \(\|R_u-R_v\|_\infty\|R_u-R_v\|_2^2\). The linear terms cancel on averaging, and the second-order term is the band variance \(\Delta^3/12\) after the factor 2. The total error is \(O(\Delta^4/(1+v)^5)\). Differentiating the Hessian expression with the same estimates gives \(A'=O((1+v)^{-5})\). We can therefore replace \(A(v)\Delta^3\) by \((\int_I A^{1/3})^3\) with the same relative error.

## Match the global lower bound and handle the unbounded edge

For the upper bound on optimal loss, truncate at \(L=M^{5/2}\) and split into \(M\) bands of equal \(\int_I A^{1/3}\). For any such band,
\[
 \frac{\Delta}{1+v+\Delta}\ll (1+L)^{1/3}/M=O(M^{-1/6}).
\]
Thus all relative errors in the local law tend uniformly to zero. The discarded tail is \(O(1/L)=o(M^{-2})\): \(J(R_v)\ll\mathbb E(1-R_v)^2\ll(1+v)^{-2}\), since \(1-R(w)=O(e^{-w})\). Summing the equal cubes yields the stated upper bound.

For the lower bound take any improving sequence of partitions and restrict to a compact interval \([0,H]\). Splitting a band into subintervals can only decrease its loss, including any portion of the unobserved outside bucket, whose full contribution was discarded. Along a sequence with total loss tending to zero the largest retained length in \([0,H]\) tends to zero: variational loss of any fixed positive-length subinterval is strictly positive. Strictness follows from the log-sum inequality since \(R_v\) and \(R_w\) are not proportional for \(v\ne w\) (at \(t=0\) they agree, and for \(t>0\) the response is strictly increasing in distance). Compactness makes the positive lower bound uniform for intervals with length bounded below. The local law applies to the at most \(M+1\) retained intervals, and summing their metric masses cubed is at least \((\int_0^H A^{1/3})^3/(M+1)^2\). First take \(M\to\infty\), then \(H\to\infty\). This proves the sharp constant without assuming a finite edge horizon.

For an iterated design with \(B\) bits and \(M=2^B-1\) named bands plus tail, the missed coefficient is of order \(4^{-B}\). The [first-hit distance mark](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42) determines where to refine, the [marked Gram subtraction](https://github.com/eliottcassidy2000/math/commit/6449c028342225c330dddd890c5aad4833f87034) removes the common scalar mode, and the [wired tensor cut pricing](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73) distinguishes local interpolation loss from the actual mass assigned to each cut. This is a finite readout theorem for the limiting pulse model, not a prime-block bound.
