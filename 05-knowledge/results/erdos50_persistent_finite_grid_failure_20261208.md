# Erdős #50: persistent finite-grid failure on a residual set

**PROVED reductions and pointwise exclusions. OPEN:** all-center nonexistence of a finite positive slope, in particular at non-anchor rational ratios such as \(3/4\). No global resolution is claimed. This extends [prime-gap spikes](erdos50_40_overnight_20261208/PRIME-GAP-SPIKES.md), [high-radical landings](erdos50_40_overnight_20261208/HIGH-RADICAL.md), and [nested small-prime budgets](erdos50_nested_small_prime_budget_20261208.md). See [the formal problem statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/50.lean) and [Tenenbaum–Toulmonde](https://tenenb.perso.math.cnrs.fr/PPP/EulerLocal.pdf) for the underlying continuous singular law and known local concentration at totient ratios.

Let \(Y=\sum_p a_p B_p\), \(a_p=-\log(1-1/p)\), with independent Bernoulli parameters \(1/p\); \(X=e^{-Y}\) has the totient-ratio law. Write \(\mu=\operatorname{Law}(Y)\), \(Y_y=\sum_{p\le y}a_pB_p\), and \(R_y=Y-Y_y\). The change \(x=e^{-t}\) preserves existence and positivity of a finite derivative at interior centers (with the corresponding positive Jacobian factor).

## 1. A finite test with an absolute error

Let \(h_n=2^{-n}\), \(\eta_n=(\log n)^{-1/2}\), and \(y_n=\lceil n/h_n\rceil\), for \(n\ge3\). Then
\[
 \Pr(R_{y_n}>\eta_n h_n)
 \le \exp[-n\sqrt{\log n}/4+3(\sqrt n-1)/2]=o(h_n^A)
\]
for every fixed \(A>0\). Indeed, \(y a_p\le2\) for \(p>y\ge2\), and \(\sum_{p>y}y a_p/p\le 3\) by comparison with \(\sum_{m>y}m^{-2}\) for integer \(y\). Bernoulli independence, \(\log(1+u)\le u\), and convexity on \([0,2]\) give \(\log\mathbb E e^{s y R_y}\le3(e^{2s}-1)/2\). Take \(s=(\log n)/4\). The same bound controls \(|X-e^{-Y_{y_n}}|\), since \(e^{-u}\) is 1-Lipschitz for \(u\ge0\).

Thus for any interval \(J\), its exact mass is bracketed by the finite head's masses on the interval shrunk and expanded at both ends by \(\eta_n h_n\), minus/plus the displayed error. In the ratio coordinate the head is rational: every location is \(\varphi(D)/D\), with weight \(\prod_{p\le y_n}(1-1/p)/\varphi(D)\). With a rational error margin exceeding \(\eta_n h_n\), rational centers and endpoints give exact rational finite sums. The bound is a uniform certificate, not an efficient enumeration at those cutoffs.

At a fixed center, differentiability with finite slope \(\lambda\) is equivalent to the dyadic rescaled interval masses converging to \(\lambda|I|\) for all bounded rational intervals \(I\) in the chosen coordinate. In one direction, use differences of CDF values; in the other direction, monotonicity yields uniform convergence of increments on compact rescaled intervals to the continuous linear limit, including for \(h/h_n\in[1/2,1]\). Using the preceding brackets, the criterion is equivalent with the finite heads in place of the full law. One can use growing rational grids at the dyadic scales by the same monotonicity argument.

The near-critical trimming scale is sharp in the following sense. If \(L=\log(1/h)\), \(y=CL/(h\log L)\), and \(C,\delta>0\) are fixed, then
\[
 \Pr(R_y>\delta h)=h^{2C\delta+o(1)}.
\]
For the upper bound, \(y a_p\le 1+O(1/y)\) and the PNT with partial summation gives \(\sum_{p>y}ya_p/p=O(1/\log y)\). Use the preceding convexity argument with this sharper bound and Chernoff parameter asymptotic to \(\log(\delta hy\log y)\sim2\log L\), chosen so the cumulant is \(O(hy)\). For the lower bound, fix \(\epsilon>0\) and select \(k=\lceil(1+2\epsilon)\delta hy\rceil\) primes in \((y,(1+\epsilon)y]\). The number of opportunities is \(\asymp_\epsilon y/\log y\); every success has probability at least \(1/((1+\epsilon)y)\), and \(k=o(y/\log y)\). The binomial probability has log at least \(-2(1+2\epsilon)C\delta L+o(L)\), since both \(\log k\) and \(\log\log y\) are asymptotic to \(\log L\). Those jumps exceed \(\delta h\). Let \(\epsilon\) decrease. This is about unconditional tail probability, not an estimate of how the head lands.

## 2. A bounded cylinder already destroys a finite slope

Write \(t_D=\log(D/\varphi(D))\) for a squarefree finite address. If a finite derivative exists at an interior \(t\), every sequence \(d=|t_D-t|\to0\) with \(d>0\) must satisfy
\[
 d\log(1/d)\,\varphi(D)\longrightarrow\infty.
\]
Otherwise \(D=O(1/(d\log(1/d)))\) along a subsequence, because \(\varphi(D)/D\to e^{-t}>0\). Freeze the exact head at cutoff \(1/d\) to the cylinder \(D\), which has probability \(\asymp1/(\varphi(D)\log(1/d))\gg d\). The independent tail has mean \(O(d/\log(1/d))\), putting \(1-o(1)\) of that cylinder inside an interval of width \(o(d)\) starting at \(t_D\). A finite derivative at \(t\) makes the mass in such an interval \(o(d)\), from either side. This yields the contradiction even when the cylinder mass divided by \(d\) remains bounded. For a collective version, use a common cutoff and sum the disjoint cylinder weights of marks in one moving interval of width \(o(d)\) at distance \(O(d)\); a total \(\gg d\) again contradicts differentiability. An arbitrary growing collection of such intervals is not interchangeable with one interval.

A borderline explicit family results by taking successive selectable primes in two disjoint, separated fixed-ratio ranges on the scale \(D\log D\), where \(D\) is the product already chosen. Each next jump is of order \(1/(D\log D)\); the later jumps are negligible compared with it. The two separated choices give distinct limits and yield uncountably many excluded centers near any finite anchor. Finite anchors are dense: at any desired precision choose all eligible primes above a fixed large prime until their contributions first pass the target, using divergence of \(\sum_p1/p\) and the small jump bound. For a rational non-anchor \(x=A/B\) the ordinary spacing \(|x-\varphi(D)/D|\ge1/(BD)\) obstructs this particular test.

## 3. Persistent finite-grid failure, simultaneously in every rational window

Fix any positive sequence \(b_n=o(2^n/n)\). There is a dense \(G_\delta\) of centers \(t>0\) where, for **every** bounded rational interval \(I\) of positive length,
\[
 \liminf_{n\to\infty}\frac{\mu(t+h_nI)}{h_n}=0,\qquad
 \frac{\mu(t+h_nI)}{h_n}>b_n\quad\text{infinitely often}.
\]
The large excursions can also be made to tend to infinity (replace \(b_n\) by \(\max(b_n,n)\)); the same phenomenon holds with the finite heads, using the error brackets in §1. This proves persistent failure of every finite positive flat slope on a residual set, not on all centers.

For the upper excursions, in an arbitrary open interval of prospective centers choose a fixed finite anchor near the middle. Place that anchor strictly inside a translate \(t+h_n I\) at relative distance bounded away from either boundary. Freezing its address through \(1/h_n\) costs \(\asymp_D1/n\), and Markov bounds the remaining independent tail by \(o(h_n)\) with probability \(1-o(1)\). Consequently the normalized mass exceeds \(b_n\) at all sufficiently large \(n\) at these adjusted centers, and strictness persists on an open neighborhood by continuity of the full law. This makes the union of the successful open sets for \(n\ge N\) dense, for every \(N\). For the lower excursions, the points of derivative zero are dense by singularity (indeed they have full Lebesgue measure), so for each \(\epsilon>0\) their normalized masses are eventually \(<\epsilon\). Again use continuity and take the open unions for \(n\ge N\). Intersect over integer \(N\), a vanishing sequence of \(\epsilon\), and the countable family of rational windows. To see the head assertion, use two smaller and larger fixed rational windows strictly nested inside and outside the specified window and apply the uniform truncation bracket. Strict certificates on an open interval of centers can be represented by rational endpoint brackets and finite rational sums in the ratio coordinate.

## 4. The tournament analogy and the exact remaining quantifier

For a tournament with Hamiltonian path count \(H>1\), the [odd-cycle expansion](https://arxiv.org/abs/2307.05569) gives \(H\ge1+2c_3\), with \(c_3\) the number of directed triangles. Every vertex of a nonsingleton strong component belongs to a directed triangle (otherwise its in-neighbors beat all its out-neighbors and it is not in a strong component). Removing singleton strong components leaves \(H\) unchanged by the ordinal-product rule. Therefore any fixed target \(H\) needs at most \(3(H-1)/2\) vertices. Finiteness at every graph size becomes one finite test at the prescribed target.

The analogous claim for #50 is not true just by saying that every scale has finitely many heads. The target center stays fixed while the table size and the needed weighted address height can grow without bound. To finish #50, show for **each** center and each \(\lambda>0\) that some rational test window and fixed tolerance fail infinitely often. The Baire proof cannot discard its exceptional meagre set. A concrete next target is to force a weighted overshoot or deficit at a fixed rational non-anchor, keeping the [necessary rare small-prime prefixes](erdos50_nested_small_prime_budget_20261208.md) instead of applying an unconditional frequency bound to the landing-conditioned law.
