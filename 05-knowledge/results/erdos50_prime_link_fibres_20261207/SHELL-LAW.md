# Erdős #50: resolving the largest-prime shell with the original weights

We refine the [fixed-power head transfer](../pollock_erdos50_20261207/PRIME-STAR-TANGENTS.md) and the [Farey prime budget](../erdos50_farey_prime_budget_20261207/FAREY-BUDGET.md). All distributions here use the original Bernoulli probability \(1/p\); marked classes are disjoint pieces of that probability, not tilts.

Write \(a_p=-\log(1-1/p)\), \(\nu_y=\operatorname{Law}(\sum_{p\le y}B_p a_p)\), and \(\mu=\nu_\infty\). Assume the CDF of \(\mu\) has finite positive derivative \(\lambda\) at \(t\). Let \(I\) be a fixed bounded interval of positive length. Fix \(30/43<\beta_1\le\beta_2<1\) and take
\[
 h^{-\beta_1}\le P\le h^{-\beta_2},\qquad 2P\le y\le 1/h .
\]
Under the head through \(y\), an **isolated shell landing** in \(t+hI\) has exactly one selected prime in \((P,2P]\) and no other selected prime greater than \(P\).

**The shell law** is
\[
 \Pr(\text{isolated shell landing})\sim
 \frac{\lambda |I|\,h\log 2}{\log y}.
 \tag{1}
\]
The asymptotic is uniform in the displayed range. Allowing several selected shell primes while still forbidding selections above \(2P\) adds only \(O(h/(\log P\log y))\). A shrinking shell is not covered by weak convergence of the marked Poisson law; (1) resolves one dyadic shell at a time.

## Proof and the prefix ledger

The exact formula for the isolated contribution is
\[
 \prod_{P<p\le y}(1-1/p)
 \int\sum_{P<p\le2P}\frac{1}{p-1}\,
 \mathbf 1_{t+hI}(x+a_p)\,d\nu_P(x).
 \tag{2}
\]
For \(r=t-x\) strictly inside the range \((a_{2P},a_P)\) and outside a fixed margin \(\delta/P\) at both ends, the window in prime coordinates has length asymptotic to \(|I|h/r^2\) at size \(1/r\). [Guth–Maynard, Corollary 1.3](https://arxiv.org/html/2405.20552v2) applies uniformly: \(hP^2\gg P^{17/30+\epsilon}\) for some fixed \(\epsilon>0\), and intervals exceeding their upper length range can be subdivided as in the previous cutoff argument. The sum in (2) is asymptotic to \(|I|h/(r\log P)\). For boundary strips and elsewhere, it is bounded by \(O_I(hP/\log P)\) on \(r\in[a_{2P}-O_I(h),a_P+O_I(h)]\) and vanishes off that interval; the short interval prime bound applies to an enclosing interval even when the shell clips the window. The edge strips have mass \(O(\delta/P)+o(1/P)\) because the head \(\nu_P\) at scale \(1/P\) has the flat tangent \(\lambda\). This last fact already follows from the mean-tail comparison at \(\alpha=1\). Thus
\[
 \int_{a_{2P}<t-x<a_P}\frac{1}{t-x}\,d\nu_P(x)\longrightarrow\lambda\log2 .
 \tag{3}
\]
Combine (3), the pivot asymptotic, \(\delta\downarrow0\), and the Mertens factor \((1+o(1))\log P/\log y\) to obtain (1).

For \(k\ge2\) selected primes in the shell, hold \(k-1\) primes fixed and designate the largest displacement as pivot. Its relative weight sum is \(O_I(hP/\log P)\). The independent head must lie within \(O((k+1)/P)\) of \(t\), costing \(O((k+1)/P)\) by local bounded slope and head comparison. This centered bound continues to hold as an upper bound for larger radii after increasing its constant. Sum over the other distinct primes at total weight at most \((C/\log P)^{k-1}/(k-1)!\), then apply the same empty-band factor. This proves the claimed error, without marking a particular prime more than once.

For a rational non-anchor \(e^{-t}=A/B\), every eligible prefix at \(r\asymp1/P\) has squarefree prime product \(D\gg_{B,t}P\) by the rational determinant inequality. Since its ratio is near \(e^{-t}\), \(\varphi(D)\gg_{B,t}P\). Its original head atom has size \(O(1/(P\log P))\) by Mertens. Thus **one entire prefix fibre**, including all its compatible pivot primes in the shell, contributes at most \(O(h/(\log P\log y))\). Any bank of \(o(\log P)\) prefixes gives a vanishing fraction of the required shell mass. A hypothetical positive derivative must use \(\gg\log P\) different prefix histories in *each* shell. A given prefix can contribute to at most two adjacent dyadic shells, since \(t-x\) determines a unique real pivot up to a relative \(O(hP)\) error. Across the fixed exponent band with \(\beta_1<\beta_2\), at least \(\gg(\log(1/h))^2\) different histories are needed. This is a quantitative deficit for bounded or logarithmically undersized banks with unchanged weights, not a bound on the total number of available prefixes.

There is an exact unnormalized capacity to test. Put \(R(S)=\prod_{p\in S}(p-1)\), \(x_S=\sum_{p\in S}a_p\). A finite positive slope would entail
\[
 \frac{1}{\log P}
 \sum_{\substack{S\subseteq\{p\le P\}\\ a_{2P}<t-x_S<a_P}}
 \frac{1}{R(S)(t-x_S)}
 \ \longrightarrow\ e^\gamma\lambda\log2 .
 \tag{4}
\]
That is (3) with exact probabilities substituted. Sparse banks or testing just one closest atom do not imply (4).

## A regime with exact modular phase proportions

For fixed \(A_0>0\), the same isolated-shell formula holds at \(P=h^{-1}/(\log(1/h))^{A_0}\) and \(2P\le y\le1/h\). In this regime the prime interval has length comparable to \(P/(\log P)^{A_0}\). The [fixed-modulus prime number theorem with its Siegel–Walfisz error](https://kskedlaya.org/ant/chapter-11.html) shows that, on further imposing \(p\equiv b\pmod q\), for any fixed \(q\) and unit \(b\), the leading term in (1) is divided by \(\varphi(q)\). The modular statement here is restricted to this logarithmic-scale regime; no short-interval theorem in growing moduli is presumed. The factor is uniform in the prefix away from shell edges. With a smooth compact shell weight inside \((1,2)\), equality up to \(o(h/\log y)\) between the unit marks in fact follows with only bounded local slope: it uses uniform prime asymptotics and the centered head bound, not a positive tangent.

For \(q=5,17\) project \(p\bmod q\) to the unoriented step \(\{\pm(p\bmod q)^2\}\). Each step gets four residues. At 5 the marked mass collapses into one step; at 17 it divides evenly among four. Thus these residue labels cannot by themselves force a signed imbalance in the well-resolved outer shell. A correlation with the lower prefix or unresolved shorter apertures would be needed. See the [literal modular-link geometry](LINKS-AND-SPIKES.md) for what this projection does and does not preserve.
