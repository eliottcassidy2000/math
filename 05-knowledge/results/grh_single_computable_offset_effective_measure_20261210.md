# One deterministic computable offset for the Gaussian GRH mark

The [one generic offset theorem](https://github.com/eliottcassidy2000/math/commit/a6dfdc1560931007d7ef5523ce7e2810adc3fd28) proves that almost every fixed offset works. This alone need not supply a computable point. An arithmetic admission test for the bad events gives an effectively measurable positive-measure set and hence a **single deterministic computable offset**, common to every fixed primitive Dirichlet character. The construction is not claimed efficient: computing more bits of the offset can entail much more work than a direct grid test. It does not bound the prime stream.

Use the [finite Gaussian prime probe](https://github.com/eliottcassidy2000/math/commit/dd3f64b37718690e6fb054e6aa0003ef14b1163a) at centers \(T=j\log2\). Set \(M=\max(1,\lfloor j^{1/4}\rfloor)\); for each center use its fixed prime cutoff, independent of the offset. Parametrize the offset by \(v\in[0,1]\), so the observation time is \(T+v\log2\). For each primitive character enumerated by an index \(i\ge1\), let \(f_{i,j}(v)\) be the literal finite normalized prime sum with real Gaussian terms (prior to rounding), allowing complex character values.

Each \(f_{i,j}\) is uniformly computable and real analytic in \(v\), with finite arithmetic input. Its maximum modulus \(S_{i,j}\) on \([0,1]\) is computable from uniform rational approximations and a derivative bound. Fix any deterministic algorithm to produce a nonnegative rational \(s_{i,j}\) within 1 of \(S_{i,j}\). Put \(b_j=\lceil j^{9/10}\rceil\). If \(s_{i,j}<2^{3b_j}\), take the candidate bad set to be empty. Otherwise take the relative sublevel set
\[
        U_{i,j}=\{v\in[0,1]: |f_{i,j}(v)|<2^{-b_j}s_{i,j}\}.
\]
Neither the growth exponent nor a zero location is an input to this construction.

## Admission: trade unknown starting times for certified measure budgets

Every candidate has computable measure, uniformly in its finite input. When the flag fires, \(|f_{i,j}|^2-(2^{-b_j}s_{i,j})^2\) is a real-analytic function on a neighborhood of the interval and is not identically zero, since the threshold is strictly below its maximum. Its zero set on \([0,1]\) is finite. A rational subdivision with certified function enclosures gives increasing lower and decreasing upper area bounds until the specified tolerance is reached: the cells of uncertain sign shrink to this finite boundary. No root isolation or bound on the number of roots is needed. The same calculation gives the measure of a finite union of candidates inside any rational interval, since the union's boundary is contained in the union of their finite boundaries.

Give \((i,j)\) the budget \(\epsilon_{i,j}=2^{-i-3}/(j+1)^2\). Compute an upper bound on \(|U_{i,j}|\) with overestimate at most \(\epsilon_{i,j}/4\). **Admit** the event only if that rational upper bound is at most \(\epsilon_{i,j}\). This is a terminating decision with no equality-to-a-real-value test. The positive-measure closed set
\[
   \mathcal C=[0,1]\setminus\bigcup_{\rm admitted} U_{i,j}
\]
is effectively measurable inside every rational interval: approximate the measure of the finite admitted union in a sufficiently large rectangle of indices and use the computable sum of the remaining budgets. Its total measure is greater than \(1/2\).

Choose a point deterministically by bisecting \([0,1]\) repeatedly. In the two closed children dovetail the certified measure calculations until a child is shown to have positive intersection measure with \(\mathcal C\); take the first by a fixed order of search. One child always succeeds. The nested intervals give arbitrarily fine rational enclosures of one real \(v_*\) in \(\mathcal C\), by closedness. This supplies a program for one offset, not a random draw or a search for an unjustified rational offset.

## Why the admission rule eventually keeps every important event

For a fixed character, the cited Gaussian decomposition gives \(f_{i,j}=P_j+E_j\) on the whole interval, where \(P_j\) is an exponential polynomial with \(N_j=O_i(j^{1/8}\log(2+j))\) terms, real exponents bounded in magnitude by \(1/2\) in the physical offset coordinate, and \(\|E_j\|_\infty\le 2^{b_j}\) eventually. The latter follows from the Gaussian truncation and the prime-power bound of size \(\exp(O_i(T/M)+O_i(\log T))\), far smaller than \(2^{b_j}\). For a flagged candidate the relative threshold is much larger than the error scale. Specifically \(\|P_j\|_\infty\ge s_{i,j}/2\), while \(\sup_{U_{i,j}}|P_j|\le 2\cdot2^{-b_j}s_{i,j}\). [Nazarov's inequality](https://www.mathnet.ru/php/archive.phtml?jrnid=aa&option_lang=eng&paperid=397&wshow=paper) gives
\[
             |U_{i,j}|\ll \exp(-c\,b_j/N_j)
\]
for large \(j\). A single retained frequency uses the same conclusion directly since its modulus changes by only a bounded factor on the interval. For fixed \(i\) this is eventually smaller than \(\epsilon_{i,j}/2\), regardless of the ineffective or unknown starting index. Hence *every* candidate for that character is eventually admitted by the rational measure test.

If an off-line zero exists, the prior maximum theorem gives \(\log S_{i,j}/T\to a_*>0\); therefore the flag eventually fires. At the computed offset, exclusion from the admitted sets implies \(|f_{i,j}(v_*)|\ge2^{-b_j}s_{i,j}\), while the supremum gives the reverse upper envelope. Since \(b_j=o(T)\), the exact positive growth rate is \(a_*\) at that same offset for every fixed off-line character. On GRH the previously established uniform subexponential upper bound applies there as well. Evaluating \(v_*\) to a sufficiently fine rational approximation and then taking the certified rational prime mark preserves the rate; for example crude differentiation of the finite Gaussian sum bounds the derivative by \(\exp(O(T))\) with an absolute leading constant at large \(j\), so one can require arbitrarily strong exponential offset precision. The separate precomputation of that precision is not free.

The key difference from merely knowing the exceptional set is null is that only events with independently computed small measure enter the closed avoidance set. This allows computation without an effective uniform tail of zero-side constants and still keeps all asymptotically relevant bad events.
