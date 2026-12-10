# Vitali packing gives the exact natural measure of the Farey ceiling

December 10, 2026. The [Farey ceiling gauge test](affine_smith_farey_ceiling_gauge_series_test_20261210.md) makes the critical Hausdorff measure zero. The matching **packing** measure is not just positive: it is exactly uniform slope mass pushed onto the ceiling. This returns to the older [Vitali deletion approach to arithmetic landing mass](erdos50_vitali_event_preserving_deletion_20261208.md), but in a chart where the packing density can be identified pointwise. There is an exact golden coefficient, relevant to the [older Minkowski–Farey Collatz address dictionary](../../01-canon/theorems/THM-4714-collatz-parity-numbers-are-mandelbrot-external-angles-and-minkowski-farey-addresses.md).

Let \(E=C_p((0,1)\setminus\mathbb Q)\) in one unit band, where \(C_p(\rho)\) is the mechanical ceiling. Let \(\nu=(C_p)_*(d\rho)\) be the pushforward of Lebesgue measure on irrational slopes in the band. For small positive \(r\) put \(g(r)=(\log_p(1/r))^{-2}\). Normalize centered packing premeasure by charging \(g(\operatorname{diam} B)\) for each disjoint interval centered in the packed set, and take the usual countable-cover outer regularization.

Then for every Borel \(A\subseteq E\),
\[
 \boxed{\qquad \mathcal P^g(A)=\nu(A). \qquad}
\]
In particular \(\mathcal P^g(E)=1\), although \(\mathcal H^g(E)=0\). For \(s>2\) the packing measure of \(E\) is zero at gauge \((\log_p(1/r))^{-s}\), and for \(s<2\) it is infinite.

## The local denominator ratio is the exact coefficient

For irrational \(\rho\), let \(\mathcal I(\rho)\) be its successive mediant-tree Farey intervals, with endpoint denominators \(b,d\). At \(x=C_p(\rho)\) one has
\[
 \liminf_{r\downarrow0}\frac{\nu(B(x,r))}{g(2r)}
 =
 \liminf_{I\in\mathcal I(\rho),\ |I|\downarrow0}
       \frac{\max(b,d)}{\min(b,d)}.
\]
Indeed the [least-denominator metric](affine_smith_farey_ceiling_irrationality_local_precision_20261210.md) gives, for \(r=p^{-N}\), uniformly in \(\rho\),
\[
 C_p(F_{N+C}(\rho)\setminus\mathbb Q)
 \ \subseteq\ B(x,r)\cap E\
 \subseteq\ C_p(F_{N-C}(\rho)\setminus\mathbb Q)
\]
with an absolute-in-\(N,\rho\) integer \(C=C(p)\), where \(F_m(\rho)\) is its Farey cell at order \(m\). The same sandwich holds for any fixed dilation of the test ball by increasing \(C\). This follows because a cell of order \(m\) has no interior fraction of denominator at most \(m\), while crossing such a fraction creates a ceiling difference at least \((1-p^{-1})p^{-m}\). Replacing a real radius by its consecutive powers of \(p\) only changes \(N\) by \(O(1)\). The cell mass is exactly \(1/(bd)\), and a neighbor pair is present at Farey orders \(\max(b,d)\le m<b+d\). In the lower bound use \(m=N+C\), so \(N^2/(bd)\ge(1-o(1))\max(b,d)/\min(b,d)\). For the reverse inequality use the chosen cell at \(N=\max(b,d)+C\); the upper sandwich reads this very cell, and \(N^2/(bd)=(1+o(1))\max(b,d)/\min(b,d)\). Both denominators tend to infinity along any irrational path.

The coefficient is at least 1 everywhere, with the uniform bound \(\nu(B(x,r))\ge(1-o(1))g(2r)\) on all \(x\in E\), since \(b,d\le N+C\) in the lower sandwich. It equals 1 almost everywhere for Lebesgue slope. For each fixed \(A\), almost every continued-fraction expansion contains infinitely many successive pairs \(a_j\ge A,\ a_{j+1}=1\): the conditional tail-density comparison of the [gauge proof](affine_smith_farey_ceiling_second_log_gauge_20261210.md#the-two-farey-costs) gives probability \(\gg 1/A\) for that pair at each disjoint two-digit attempt, uniformly in the past. On such a turn, consecutive convergents bound a Farey cell and
\[
 q_{j+1}/q_j=1+q_{j-1}/q_j\le1+1/A.
\]
Take a sequence of increasing \(A\)'s. At the golden slope \(\rho=(\sqrt5-1)/2\), in contrast, every deep mediant interval has consecutive Fibonacci denominators, so the coefficient equals \((1+\sqrt5)/2\). Having the same logarithmic *dimension* does not make the local mass coefficients equal.

## Exact packing, by disjoint selections

Write \(G\subset E\) for the full-\(\nu\)-measure set with the almost-balanced turns above. There is a uniform lower bound \(\nu(B)\ge(1-o(1))g(\operatorname{diam} B)\) for all small balls centered in \(E\). Thus the premeasure of \(E\cap I\) for an open interval \(I\) is at most \(\nu(\overline I)=\nu(I)\): every disjoint packing with diameter bounded by \(\delta\) lies in a \(\delta\)-neighborhood of \(I\), and \(\nu\) has no atoms. For Borel \(A\subset E\), cover it by an open set of \(\nu\)-mass arbitrarily close to \(\nu(A)\), and use its component intervals in the countable-cover definition. This proves the upper packing bound.

For every \(x\in G\), its almost-balanced cells also provide arbitrarily small intervals \(B\) centered at \(x\) with
\[
 \nu(10B)\le (1+\eta)g(\operatorname{diam}B)
\]
for each fixed \(\eta>0\). Indeed choose Farey order \(\max(b,d)+O(1)\) using the upper sandwich for the dilated ball; the dilation only changes that bounded offset. For any subset \(F\subset E\), apply the elementary Vitali disjoint selection to these intervals at centers in \(F\cap G\), with scale at most \(\delta\). The selected intervals are pairwise disjoint and their tenfold dilates cover \(F\cap G\). Thus \(\nu^*(F\cap G)\le(1+\eta)\sum g(\operatorname{diam}B)\). Letting \(\delta,\eta\) go to zero proves that its packing premeasure is at least \(\nu^*(F\cap G)\). Apply this to every member of any countable cover of \(A\) to get the lower packing bound, since \(\nu(A\setminus G)=0\). The factor 10 is immaterial: it costs a bounded number of address digits, and \(g(10r)/g(r)\to1\). Multiplying the gauge by a factor tending to zero or infinity now gives the two exponent assertions.

## A precise limit of the older address analogy

In the [October Farey/Minkowski chart](../../01-canon/theorems/THM-4714-collatz-parity-numbers-are-mandelbrot-external-angles-and-minkowski-farey-addresses.md), the slope coding is associated with a *singular* Minkowski address law rather than Lebesgue slope. The packing identity shows that any such singular slope law, pushed through \(C_p\), is concentrated on a set of zero \(g\)-packing measure, even though all its individual irrational addresses belong to \(E\). In particular the golden two-cycle's coefficient is distinguished pointwise, not representative of generic slope mass. No Collatz descent claim follows. What the common Farey geometry does provide is an exact test for whether two sampling procedures, sharing an underlying address chart, remain equivalent after changing precision.
