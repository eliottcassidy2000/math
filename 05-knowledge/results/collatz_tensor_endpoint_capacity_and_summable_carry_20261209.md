# Collatz: use the endpoint register twice

Let \(T(x)=x/2\) for even \(x\) and \((3x+1)/2\) for odd \(x\). The stopping problem is pointwise, so do not treat the branch bits of a particular survivor as independent random bits. Instead count all legal words on their exact binary domains, then impose an *injective endpoint* constraint on a single trajectory. This gives a finite power-saving budget for all the additive terms along that trajectory.

## A self-consistent two-register packing estimate

Put \(\alpha=\log_3 2\), \(\beta=H_2(\alpha)=0.9499555271883304\ldots\), where \(H_2\) is binary entropy, and \(\delta=1-\beta>0\). Uniformly over intervals \([a,a+X)\) and all finite repetition-free trajectory segments, the number of segment states in the interval is
\[
O\!\left(X^\beta/\sqrt{\log(2X)}\right).
\]
The same holds for a divergent orbit by taking finite prefixes. A cycle may be counted once. For more historical context, [García–Tal (Acta Arithmetica, 1999), equation (6)](https://matwbn.icm.edu.pl/ksiazki/aa/aa90/aa9033.pdf#page=2) already gives a uniform power-sparsity estimate by synchronous coalescence, and [the reciprocal-sum discussion](https://mathoverflow.net/questions/513539/is-it-known-that-a-divergent-collatz-trajectory-must-have-summable-reciprocals) explains its summability consequence. [Heraiwa et al.](https://hexagonmath.org/pdf/2611.00033v1) give separate reciprocal bounds. The point here is the explicit self-consistency estimate with the entropy exponent and log saving, not novelty for qualitative summability.

Here is the proof. Let \(P(X)\) be the supremum of the segment counts above for intervals of length at most \(X\). Fix \(h=\lfloor\log_2 X\rfloor\). Discard the last \(h\) entries of the segment, so every other starting point has its \(h\)-step endpoint in the segment. The mapping to endpoints is injective on these states (their time indices remain distinct and the segment is simple). Let \(b\) be the number of odd inputs in the \(h\)-step word. Its action has the form
\[
T^h(x)=3^b2^{-h}x+e,\qquad 0\le e\le (3/2)^h-1.
\]
Each word occurs on exactly one residue class mod \(2^h\), by the Terras–Everett parity bijection.

Take \(r=\lfloor\log_3(2^h/64)\rfloor\). The contribution of all \(b>r\) on a length-\(X\) interval is at most \(3\sum_{b>r}\binom hb=O(g(X))\), where \(g(X)=X^\beta/\sqrt{\log(2X)}\). Indeed \(r=\alpha h+O(1)\), the ratios of successive binomial terms in the upper tail are uniformly less than 1 for large \(h\), and Stirling gives the stated bound. This is an exact count of possible starting **addresses**, not an independence assumption on the iterates.

For each \(b\le r\), the endpoint lies in an interval of length at most \(L_b=X3^b2^{-h}+(3/2)^h+2\). By injectivity, there are at most \(P(L_b)\) of them in the segment; **reuse the same orbit bound at the endpoint**, rather than counting arbitrary integers there. This closes by induction on integral interval length (round up \(L_b\)). To see the contraction, separate the \(b\)'s for which \(X3^b2^{-h}\ge X^{2/3}\). For these and large \(X\), \(L_b\le 2X3^b2^{-h}\), and \(\log(2L_b)/\log(2X)\ge 2/3-o(1)\). Consequently their total \(\sum g(L_b)/g(X)\) is bounded by
\[
2(2/64)^\beta/(1-3^{-\beta})<1/4
\]
for all sufficiently large \(X\). The other groups are at most \(h+1\) intervals of length \(\le2X^{2/3}\), so their total is \(o(g(X))\). All widths are strictly smaller than \(X\). Thus \(P(X)\le h+O(g(X))+\sum_{b\le r}P(\lceil L_b\rceil)\) proves \(P(X)=O(g(X))\), starting with any fixed large base cutoff. Dropping the logarithmic saving or using explicit Stirling bounds makes the recurrence immediately effective.

This is a two-register capacity argument: the binary domain counts exceptional words; the endpoint register is a partial matching from occupied start sites to occupied arrival sites. Coupling the two by injectivity is what buys the recursive contraction. Multiplying two marginal probabilities would not impose this conservation rule.

## A pointwise, time-independent bound on the +1 budget

If every state of a simple prefix is at least \(m\), summing the packing estimate over dyadic shells gives
\[
\sum_{\text{states in the prefix}}\frac1x
 \ll \frac{m^{-\delta}}{\sqrt{\log(2m)}}.
\]
Indeed each shell of length \(2^i m\) contributes at most a constant times \((2^i m)^{-\delta}/\sqrt{\log(2^{i+1}m)}\). This bound is uniform in prefix length; all intermediate values may be large with no upper bound. If \(b_j\) is the number of odd inputs before time \(j\), write
\[
T^j(n)=n\,\rho_j\exp(B_j),\quad
\rho_j=3^{b_j}2^{-j},\quad
B_j=\sum_{\substack{i<j\\x_i\ {\rm odd}}}\log(1+1/(3x_i)).
\]
Now \(B_j\ll m^{-\delta}/\sqrt{\log(2m)}\) while a simple prefix remains above \(m\), since \(\log(1+1/(3x_i))\le1/(3x_i)\). A first-drop certificate for \(n\) is therefore any prefix, before a repeated state, with
\[
j\log2-b_j\log3 > C\,n^{-\delta}/\sqrt{\log(2n)}
\]
for a fixed sufficiently large effective \(C\). The bound cannot force this left-hand event by itself. Conversely a putative divergent orbit has \(x_j\to\infty\), \(B_j\to B_\infty<\infty\), and hence \(\rho_j\to\infty\); it cannot keep coming back to coefficient one. At any suffix minimum \(m\), the entire future correction product lies between 1 and \(1+O(m^{-\delta}/\sqrt{\log(2m)})\). For a cycle of minimum \(m\), apply the bound to one period of distinct inputs: its total coefficient deficit is positive but at most the same bound. The two situations are genuinely different.

One extra equivalent geometric constraint is a lower bound on the record heights of any hypothetical divergent trajectory. If \(M_j=\max(x_0,\ldots,x_{j-1})\), then \(j\ll M_j^\beta/\sqrt{\log(2M_j)}\), so \(M_j\gg (j\sqrt{\log(2j)})^{1/\beta}\). This is a bound on running maxima, not a claim about every individual iterate or about a proof of escape/non-escape.

## What still has to be excluded

On the surviving branch the \((+1)\)-budget can no longer grow to compensate for an arbitrarily late negative log coefficient: it has a finite ceiling that tends to zero with the chosen lower height. The missing theorem is a **pointwise negative excursion** of the log coefficient below that ceiling, or a direct contradiction to the positive drift-to-infinity scenario, plus exclusion of positive cycles other than the known one. [Tao's almost-all transport](https://arxiv.org/abs/1909.03562) is a distribution statement, not such an individual exclusion. And the [Mersenne suffix construction](https://github.com/eliottcassidy2000/math/blob/d3815cebf48c77547ec314526196fc01198ad163/05-knowledge/results/collatz_first_drop_27_and_mersenne_reattachment_20261209.md) shows why arbitrary finite address agreement cannot force uniform negative drift. A promising next constraint would use several endpoint registers simultaneously, including their shared ordering along the same simple path, rather than increasing the precision of any single register alone.
