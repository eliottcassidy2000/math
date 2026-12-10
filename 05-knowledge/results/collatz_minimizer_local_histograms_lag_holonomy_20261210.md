# Local blindness and exact lag statistics in minimum-run Collatz charts

**Proved in the positive homogeneous endpoint chart.** Fix the block order, widths, active multiplicities and phase masses of a run-minimizing chart in the [one-type](collatz_second_run_gap_all_widths_idle_plateau_20261210.md) or [mixed](collatz_mixed_clock_exact_second_gap_20261210.md) classification. All admissible choices of the phase flags have the same horizontal and vertical run-length histograms, and the same frequency of every decorated block window of length at most \(c\), the number of clocks. The first window that can distinguish the flags repeats one clock. Its two-point statistics, and all later two-point lags, have an exact finite generating polynomial involving the holonomy of a unit cycle. This refines the [full enumeration of minimum-run words](collatz_enumerate_run_minimizing_cyclic_words_20261210.md), not a claim about Collatz trajectories.

## 1. Run lengths and windows that do not revisit a clock

Let \(b_i,w_i\) be the active multiplicity and height width of block \(i\), and let \(P_i\) be the probability over the finite \(m\)-clock that its boundary with block \(i+1\) makes no rise. Both blocks have two possible heights, and their adjacent extrema touch. A no-rise needs the left profile high and the right profile low. Two consecutive boundaries cannot both be no-rises, since the middle block would have to be low and high at the same visit, including across the seam.

Thus, per clock period, there are exactly \(mP_i\) merged horizontal runs of length \(b_i+b_{i+1}\) at edge \(i\), and \(m(1-P_{i-1}-P_i)\) solo runs of length \(b_i\) centered at block \(i\). Terms giving the same numerical length must be added. At each boundary the possible vertical jumps are \(0,w_i,w_{i+1},w_i+w_{i+1}\), for high-low, low-low, high-high, and low-high respectively. Every positive jump is a separate vertical run, since there are intervening horizontal edges. Their frequencies are the corresponding two-flag probabilities.

More generally a decorated block observation keeps the ordered clock labels (or knows the starting block in the fixed cyclic order) and the low/high bit at each visited block. Any window of length at most \(c\) sees distinct clock axes. By CRT, their residue inputs are independent, conditionally on the parity row when twisted, even if some inputs are at clock cell \(k+1\) because of crossing the seam. Hence every such frequency is determined by the phase masses, sign choices and widths, not the internal flags. This proves the run-histogram assertion and gives a sharp first *possible* distinction at length \(c+1\). At that length the repeated flag is seen at lag one; observing the two visits \(t\) cells apart similarly reads lag \(t\). For a twisted flag, complement according to the parity difference \(t\bmod2\); thus the equality probability of the two visits still determines the same base overlap without a parity mark.

## 2. Exact lag histogram in a saturated phase

Let \(q=p^e\), \(h=q/p\), and take a rare flag \(S\subset\mathbb Z/q\) containing one point in each fiber modulo \(h\). Complementing the flag does not change its mismatch count below. For \(t\not\equiv0\bmod q\), put \(d=\gcd(t,h)\), \(\ell=h/d\), and
\[
                        M_t=h-|S\cap(S-t)|.
\]
The polynomial enumerating \(M_t\) over all \(p^h\) flags is exactly
\[
                \big((1+(p-1)z)^\ell-(1-z)^\ell\big)^d.       \tag{1}
\]
In particular every overlap from \(0\) through \(h-d\) occurs. If \(q\) is prime this interval is the single overlap zero, so length \(c+1\) need not distinguish any flags there. If \(e\ge2\), lag one genuinely distinguishes flags with identical run histograms.

To prove (1), write a chosen point above residue \(r\) as \(r+h f(r)\), \(f(r)\in\mathbf F_p\). A shift by \(t\) moves \(r\) along a permutation of \(d\) cycles of length \(\ell\). On each directed edge the chosen lift is transported by its addition carry. The **total carry** around a cycle is \(t/d\) modulo \(p\), which is nonzero whenever \(t\not\equiv0\bmod q\), including the case of length-one cycles. Thus the differences between the selected lifts and the transported lifts have prescribed nonzero sum. If exactly \(k\) such differences are nonzero on a cycle, their positions can be chosen in \(\binom{\ell}{k}\) ways, and the number of nonzero \(k\)-tuples with a prescribed nonzero sum is \(((p-1)^k-(-1)^k)/p\), by the finite additive Fourier sum. The initial lift gives \(p\) choices. Summing over \(k\) yields the factor in (1), and cycles are independent. Its coefficients are positive at every degree \(1,\ldots,\ell\) for odd \(p\), proving the full range.

The result concerns uniform flags at fixed phase mass; by the free clock quotient in the [cyclic enumeration](collatz_enumerate_run_minimizing_cyclic_words_20261210.md#3-forgetting-the-time-origin-divides-by-exactly-m), rotation-invariant overlap statistics have the same distribution in the corresponding uniform cyclic-word family.

## 3. Arbitrary fiber mass: the Johnson transfer leaves only two eigenvalues

For a nonsaturated binary singleton or another allowed flag, suppose there are \(l\) marked lifts per fiber, \(1\le l<p\). Define the mismatch \(M_t=hl-|S\cap(S-t)|\). For any nonzero lag as above the exact enumerator is
\[
          \bigl(\lambda_0(z)^\ell-\lambda_1(z)^\ell\bigr)^d,\qquad
 \begin{aligned}
 \lambda_0(z)&=\sum_{k\ge0}\binom lk\binom{p-l}k z^k,\\
 \lambda_1(z)&=\sum_{k\ge0}
    \left[\binom{l-1}k\binom{p-l}k-\binom lk\binom{p-l-1}{k-1}\right]z^k,
 \end{aligned}                                                   \tag{2}
\]
with invalid binomial coefficients zero. The two polynomials are unchanged if \(l\) is replaced by \(p-l\). At zero lag the mismatch is always zero.

Gauge away the carries along a residue cycle except at the last edge; the remaining transport \(\tau\) is a nontrivial translation of \(\mathbf F_p\), hence a \(p\)-cycle. Use the matrix \(M(A,B)=z^{l-|A\cap B|}\) on \(l\)-subsets of \(\mathbf F_p\). The weighted cycle sum is \(\operatorname{tr}(M^\ell T_\tau)\) (the inverse permutation convention gives the same formula). We may replace sets by complements to suppose \(l\le p/2\).

Here is a direct explanation of why only two parts of the Johnson action survive. Filter the functions on \(l\)-subsets by the spans \(V_j\) of the incidence functions \(\mathbf1_{J\subseteq A}\) for \(|J|=j\). These spans nest, and \(V_j\) is isomorphic under permutations to the full \(j\)-subset permutation module. For injectivity, the inclusion map is a nonzero scalar times the product of consecutive up operators \(U_i\) from level \(j\) to level \(l\). With \(D_i=U_{i-1}^*\), direct counting gives \(D_{i+1}U_i-U_{i-1}D_i=(p-2i)I\), so \(U_i\) is injective for \(i<p/2\). Also \(M\) acts scalarly on each quotient \(V_j/V_{j-1}\): its image of a generator \(\mathbf1_{J\subseteq A}\) is a function of \(|J\cap A|\). Expand this function in \(\binom{|J\cap A|}{i}\), \(0\le i\le j\). All terms below \(j\) lie in \(V_{j-1}\), and the top coefficient is independent of \(J\).

The trace of \(\tau\) on \(V_j\) is zero for \(1\le j\le l\), since no proper nonempty subset is fixed by a \(p\)-cycle; it is one at \(j=0\). Thus the quotient traces are \(1,-1,0,\ldots\). The eigenvalue on \(V_0\) is the row sum \(\lambda_0\). On \(V_1/V_0\), for a point \(x\), count \(B\) containing \(x\) separately when \(x\in A\) and \(x\notin A\); their difference is precisely \(\lambda_1\). Taking the trace on the two surviving quotients gives one factor of (2). For \(l=1\) this recovers (1) without invoking any general association-scheme character table.

The [exact replay](../../04-computation/experiments/collatz_minimizer_lag_holonomy_20261210.js) checks 609,892 individual rare-flag lag observations and 2,400,376 multilift observations, and verifies equal literal run histograms for two minimizing phases with different lag-one overlap. The [angular shift readout](angular_base_shift_sharp_lag_horizons_20261210.md) suggested measuring the lag information after local frequencies have canceled; the [mixed plateau proof](collatz_mixed_clock_exact_second_gap_20261210.md) supplies the physical distinction between a boundary and its phase. No reconstruction claim from autocorrelations is made.
