# Tensor-pricing overdue weight: the square-mesh theorem and the remaining prime imbalance

Sources: OpenAI, [Euclidean geometry in the asymptotic spectrum of tensors](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf), especially Proposition 5.2 and Theorem 5.3; the repository's [signed Hall prefix board](grh_prefix_hall_signed_metagraph_20261203/README.md), [rank-ordered prime transport](growing_abc_prime_repair_20261203/TRANSPORT.md), [golden prime contrast](golden_prime_seams_20261203/PRIME.md), and [local mean-square zero-wave estimate](prime_transport_fifth_repair_20261203/FIFTH.md).

Here \(Z\) is the physical prime-norm/time cutoff, not the index of a power sample. The arrangement allows splitting weight and unrestricted matching in rank order. Extra compatibility requirements on pairs would need separate work. The first three sections hold for any finite ordered supply/demand stream and do not depend on number theory.

## 1. Literal geometry of lateness, not a new tensor axiom

A demand of weight \(w\), due at time \(d\ge0\) and assigned supply at time \(c\ge0\), costs \(w(c-d)_+\). Give its label sites \(0,d,c\). The normalized mean width on this line is \(\max(d,c)\), while the sites \(0,d\) have width \(d\). The paper's formula therefore realizes lateness as the **incremental price of appending the supply-time copy to the same label**, not the price of an independent wire from deadline to completion:
\[
w\bigl(W(\{0,d,c\})-W(\{0,d\})\bigr)=w(c-d)_+.
\]
For integral \(w\) use \(w\) independent bits. Rational weights use a common denominator and normalization; finite real weights are limits of these linear formulas. Distinct matched parcels get distinct tensor factors, so their increments add. A copy placed earlier within the anchored segment contributes nothing. For a label copied at several times, the increment charges the largest time, not all delays; one cannot merge different parcels on this basis. The arrow of time comes from the anchor and the designated baseline, not from a directional Euclidean metric.

## 2. Cut optimality and the exact tensor overlap

Let \(D(t)\) and \(A(t)\) be demand and supply weight due or arrived by \(t\). At horizon \(Z\), pad only at \(Z\) on the deficient side so totals agree, treating unresolved demands as overdue through the horizon. Compare at cuts \(t<Z\), so padding never changes the cut imbalance there. Every coupling has forward-crossing mass at least \((D(t)-A(t))_+\): subtract reverse-crossing mass from forward-crossing mass to get the imbalance. Match both streams by the same cumulative mass parameter (quantile order). At each cut their two initial mass intervals are nested, so this matching attains every cut lower bound simultaneously. Integrating gives
\[
\min \sum w(c-d)_+=\int_0^Z(D(t)-A(t))_+\,dt .
\]
This extends the older prefix-Hall certificate from the size of a deficit to the **total time it persists**, without a new choice principle. Restrictions on matching can raise the left side; the formula then remains a lower bound only.

If \(I_i\) are the overdue intervals of the matched parcels, their overlap matrix \(K_{ij}=|I_i\cap I_j|\) is a Gram matrix of indicator vectors on the time line. Its quadratic read is exactly
\[
w^\mathsf T K w=\int_0^Z(D(t)-A(t))_+^2\,dt
\]
in the optimal arrangement. Thus an \(O(Z^{2+\epsilon})\) overlap bound is sufficient by Cauchy–Schwarz (renaming epsilon). The off-diagonal entries matter: \(m\) unit-length intervals have identical diagonal data whether they coincide or are disjoint, but their energies are \(m^2\) and \(m\). In contrast their linear cost is \(m\) in either placement. The overlap bound is a route to the cost, not a necessary condition for arbitrary input sequences.

## 3. An unconditional budget: delete all motion below the square-mesh scale

For any signed cumulative sum \(S\) of a finite-variation measure \(\mu\) with \(|\mu|([0,Z])=O(Z)\), set \(S_0(t)=S(j^2)\) on \(j^2\le t<(j+1)^2\). Both positive-part maps are 1-Lipschitz, so, with truncation at \(Z\),
\[
\left|\int_0^Z S(t)_\pm\,dt-\int_0^Z S_0(t)_\pm\,dt\right|
 \le \sum_j ((j+1)^2-j^2)\,|\mu|((j^2,(j+1)^2]\cap[0,Z])
 =O(Z^{3/2}).
\]
The same bound holds after replacing \(S(j^2)\) by the ordinary cell mean on completed cells: subtract the left endpoint at most twice per cell. Thus only \(O(\sqrt Z)\) ordered **prefix imbalances**, not every event time, are needed at the target scale. For \(Z=J^2\) the signed queue cost is, up to \(O(Z^{3/2})\), the exact square-clock sum \(\sum_{j<J}(2j+1)S(j^2)_\pm\). Monotonicity in \(Z\) extends scale bounds from square horizons to all horizons. No prime cancellation was used in this deletion. In the tensor picture move each endpoint to its cell representative, bounding the changes by the ticket weight times the moved distance. The arrival and deadline labels stay paired until after the move.

This cutoff is sharp from variation alone. In each width-\(h\) cell take signed jumps \(+,-,-,+\) in four equal consecutive groups with unit magnitude: total and first moment within the cell vanish, all cell endpoints read zero, but the two triangular excursions each cost \(\asymp h^2\). Repeating for \(\asymp Z/h\) cells gives \(\asymp Zh\) in either queue. Hence a coarser resolution cannot be justified even from these two cell moments and a linear variation budget. This hostile is a bounded-jump model, not the actual primes.

For the golden factor let
\[
S(t)=\sum_{p\le t}\chi(\mathrm{Frob}_p)\log p
\]
be its degree-one contrast, split primes counted at \(4\), other \(p\equiv1\bmod5\) primes at \(-1\), the rest at zero. Chebyshev's bound gives the required linear variation. Including all prime powers instead changes the cumulative function by \(O(\sqrt t)\): the \(k=2\) layer is \(O(\sqrt t)\) and \(k\ge3\) costs \(O(t^{1/3}\log(2t))\). Integrating, the change in either lateness cost is \(O(Z^{3/2})\). Thus both the higher powers and motion inside the square cells are paid at the requested exponent. The remaining task can be written exactly as
\[
\sum_{j<J}(2j+1)S(j^2)_\pm = O_\epsilon(J^{3+\epsilon})
\]
for every epsilon, for **one** fixed orientation of the golden stream. The square-clock sum is not [Holtz's](https://arxiv.org/abs/2612.03144) signed smoothing at \(j^4\): our positive part is taken on the unsmoothed imbalance and our clock is physical elapsed time.

## 4. Why an upper bound on either golden queue is enough, and why it is not automatic

Let \(C_\pm(Z)=\int_1^Z S(t)_\pm dt\). The transform \(M(s)=\int_1^\infty S(t)t^{-s-1}dt\) initially equals the first-prime coefficient series divided by \(s\). In \(\Re s>1/2\) the higher powers are absolutely convergent and so its poles there are the poles of \(-L'/L(s)\) divided by \(s\). At a zero \(\rho\) of multiplicity \(m_\rho\), its residue is \(-m_\rho/\rho\). Use the [proved real positivity for this golden factor](golden_prime_seams_20261203/PRIME.md), which rules out poles of \(M\) on the real ray above \(1/2\).

If either \(C_\pm(Z)=O_\epsilon(Z^{3/2+\epsilon})\) for every epsilon, integration by parts gives absolute convergence and holomorphy of that part's transform on \(\Re s>1/2\). The other nonnegative part consequently has a meromorphic continuation regular at all real points above \(1/2\). An off-line pole would force its abscissa of convergence to exceed \(1/2\), but a nonnegative Mellin transform is singular at a finite real abscissa (Landau; see [Diamond–Pintz](https://www.numdam.org/item/10.5802/jtnb.687.pdf)). Contradiction. The sign is important for other factors: even without real nonvanishing the **negative** queue bound suffices if real poles have negative residues, since it leaves a putative negative real residue in the transform of the positive queue, incompatible with its nonnegativity as one approaches its real abscissa from above. The positive queue alone need not exclude a real zero in the absence of a separate sign argument.

Conversely, let \(b\in[1/2,1]\) bound the real parts of the golden zeros. The cited [local zero-wave proof](prime_transport_fifth_repair_20261203/FIFTH.md) gives a uniform local \(L^2\) bound for \(e^{-by}\Psi(e^y)\). In outline group the zero waves by ordinate intervals of width one against a smooth unit-window weight. Integrating by parts twice yields a summable interaction bound \(O((1+|\gamma-\gamma'|)^{-2})\); the bucket coefficients are \(O(\log(2+j)/(1+j))\) and square-summable. This proves \(\int_X^{2X}|S|^2\ll X^{1+2b}\) after the paid prime-power correction. Cauchy–Schwarz and dyadic summation then give \(C_\pm(Z)\ll Z^{1+b}\), **without** epsilon for this fixed factor. Thus \(b=1/2\) would give even the exact exponent. More generally for both orientations their infimal all-scale power exponent is \(1+\beta_*\), by the same abscissa argument and the inherited mean square, whether or not the supremum of the real parts is attained. Compare the [mean-square framework of Akbary–Ng–Shahabi](https://arxiv.org/abs/1306.1657).

There is already an unconditional lower-scale obstruction to charging *less*. The golden prime-only Dirichlet series has residue \(-1/2\) at \(1/2\) from removing the square layer. Hence \(M(s)\) has residue \(-1\), and
\[
\limsup_{Z\to\infty} C_-(Z)/Z^{3/2}\ge 2/3 .
\]
If this limsup is infinite there is nothing to prove. If finite, the negative-queue criterion gives GRH, so both queue transforms converge for real \(s>1/2\). With \(s=1/2+\tau\), the Abel limit \(\liminf_{\tau\downarrow0}\tau\int S_-(t)t^{-s-1}dt\ge1\) follows from the residue and \(S_+\ge0\). If \(C_-(Z)\le K Z^{3/2}\) eventually, integration by parts bounds the corresponding limsup by \(3K/2\). Let \(K\) decrease to the limsup.

**Remaining proof obligation.** No unconditional square-root bound on these coarse, signed golden imbalances is obtained from a price theorem. The exact overlap to bound is either the positive square-clock sum or its sufficient second moment of order \(J^4\) up to arbitrary subpower loss, not the fact that individual short connections are cheap. The tensor geometry certifies what may be compressed; its calculus does not produce signed prime cancellation. This is a one-factor result under the stated analytic data, not a proof of broader automorphic GRH or a transfer of the paper's circuit-compression theorem to arithmetic.
