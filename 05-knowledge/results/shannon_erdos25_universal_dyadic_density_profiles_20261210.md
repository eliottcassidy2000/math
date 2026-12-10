# A single Erdős #25 family with every dyadic natural-density profile

December 10, 2026. This adds a functional limit-set statement to [Erdős's sparse coherent blocks](erdos25_sparse_coherent_blocks_uniform_log_baire_spikes_erdos_20261210.md). Activation here is \(n\ge q\), as in that construction; replacing it by \(n>q\) leaves the same result (use a positive shift representative in the profile and spike prescriptions).

**Theorem.** There is one set of distinct moduli \(D\), of positive unactivated Haar mass \(\beta\) as small as desired, with all the following properties. Logarithmic density is \(\beta\) uniformly under common profinite shifts; the stronger independent-block-shift and arbitrary-subfamily uniformity also holds, with the appropriate Haar mass. Natural density equals \(\beta\) for Haar-almost every shift. For a comeager set of shifts the upper natural density is one, the lower is \(\beta\), and the set of uniform subsequential limits on \([1,2]\) of
\[
F_X(t)=X^{-1}\#\{n\in A_z:X\le n<tX\}
\]
is **exactly** the set of functions \(F\) with \(F(1)=0\) and
\[
 \beta(t-s)\le F(t)-F(s)\le t-s\qquad(1\le s\le t\le2).
\]
Here \(A_z\) is the activated trace of the common shift of \(D\). This result concerns the ordinary microscopic count integrated across one multiplicative window; it does not give a logarithmic counterexample.

## A single-hit stage

Interleave two kinds of stages in the earlier block schedule. Odd stages have the entire integer interval \([Q_j,C_jQ_j)\), with \(C_j\to\infty\) along odd stages, to preserve the full spikes. Even stages have \(C_j=2\) and select just those integers \(q\in[Q_j,2Q_j)\) with \(q/Q_j\in V_j\), where each finite union of rational half-open subintervals of \([1,2)\) occurs infinitely often among the \(V_j\). Use the earlier fixed-ratio long-window bound with positive summable \(\varepsilon_j\), taking the same size and separation conditions. Its upper bounds hold for arbitrary subsets, so the scheduled subsets preserve uniform logarithmic convergence, including the independent-shift version. The lower-natural-density and almost-everywhere arguments in the original proof apply to these finite stages without change. Full odd stages still give upper density one on a comeager set. They also make \(\beta>0\).

At a given even stage, prescribe \(z\equiv r\) modulo all of that stage's moduli, where \(0\le r\le Q_j/j\). In \([Q_j,2Q_j)\), an activated hit from this stage must be \(q+r\): \(r<q\) is not a hit and \(2q+r\) is outside the observation window. (For strict activation take \(r\ge1\).) Thus the current stage supplies precisely the selected pattern with an \(O(r/Q_j)\) translation error per endpoint. No future stage is active in the window.

Let \(P_{j-1}\) be the period of the unactivated prefix through \(j-1\) and \(\beta_{j-1}\) its Haar mass. Make \(Q_j\) large enough that the earlier rules are fully activated in the current window and that \((1+\#\text{intervals in }V_j)(P_{j-1}+1)/Q_j\to0\). This is compatible with all the original scheduling rules. By finite-period counting, the prefix covers proportion \(\beta_{j-1}\) on the complement of the translated selected intervals, up to the endpoint discrepancies, uniformly for every common shift. Counting the intervals themselves with weight one gives, for each fixed \(V\) and its occurrence stages \(j\to\infty\),
\[
 F_{Q_j}(t)=\beta(t-1)+(1-\beta)|V\cap[1,t]|+o(1)
\]
uniformly in \(t\), on those stages where the prescription is met. Here \(\beta_{j-1}\to\beta\) and the number of endpoints is fixed for the named \(V\).

## A dense menu, one generic shift

For each fixed \(V\) and starting stage \(m\), the union over its occurrence stages \(j\ge m\) of the prescribed events is open and dense in the profinite shifts. In any basic chart \(z\equiv b\bmod M\), take a fixed nonnegative integer \(r\equiv b\bmod M\) (positive if needed). For sufficiently late occurrences \(r\le Q_j/j\), and requiring the same representative on the current moduli and on \(M\) gives a nonempty refinement. Intersect over \(m,V\), and with the comeager full-spike event for the odd stages. Every named profile is now attained infinitely far along the same fixed shift.

The cumulative indicators \(t\mapsto |V\cap[1,t]|\), for rational finite-interval unions, are uniformly dense in all cumulative integrals of functions taking values in \([0,1]\). To see this, divide \([1,2]\) into rational mesh cells and fill the left portion of each with the desired cell integral, approximating the fill length by a rational. Errors at mesh endpoints are summable by choosing each approximation small; within a cell the discrepancy is at most twice its length. Every function with the stated slopes is absolutely continuous and has derivative in \([\beta,1]\), so the named profiles are dense in the claimed set. A diagonal sequence of occurrences gives each target profile along scales tending to infinity.

Conversely, on *any* shift and any sequence \(X\to\infty\), a fixed finite prefix covers at least \(\beta_J(t-s)X-O(P_J)\) sites of \([sX,tX)\) once fully activated there. The total number of integers in that interval is at most \((t-s)X+1\). Pass to the limit along the sequence and then let \(J\to\infty\). These bounds exclude every other profile. For Haar-almost every \(z\) the profile is just the single line \(\beta(t-1)\), as follows from natural convergence and the uniform interval-counting Lipschitz bound.
