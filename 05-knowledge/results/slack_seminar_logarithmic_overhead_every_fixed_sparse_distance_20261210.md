# Logarithmic overhead for every fixed binary distance at matching reading arity

The [four-sparse extended Hamming construction](slack_seminar_four_sparse_extended_hamming_all_degrees_20261210.md) and [sparse BCH witnesses](slack_seminar_high_degree_sparse_bch_20261210.md) give sharp or explicit algebraic examples. Tensoring fills all ranks but incurs a power-law boundary cost. A different construction fills every rank with only logarithmic redundancy: take a regular bipartite graph, retain its short-cycle exclusion, and freeze a carefully sized set of input sites. The missing bits close the entropy budget rather than the geometric boundary.

**Theorem.** For every fixed integer \(D\ge3\), all sufficiently large ranks \(r\) admit a binary linear code with
\[
r+O_D(\log r)\text{ readings},\qquad
\text{distance exactly }D,\qquad
\text{at most }D\text{ inputs per reading}.
\]
There is a Las Vegas algorithm using expected polynomial time for fixed \(D\). The logarithmic redundancy is necessary in order of magnitude by the unrestricted Hamming bound. For \(D=1\) use the identity, and for \(D=2\) use the binary pairwise cycle with one reference vertex.

## Two regimes in the same regular chart

Take \(n=r+m\), with \(m\) to be chosen. Match the \(Dn\) incidence slots of \(n\) left vertices uniformly to the \(Dn\) slots of \(n\) right vertices, with \(D\) slots at every vertex. Freeze the last \(m\) left vertices to zero. Each right output reads the XOR of the active neighbors. For \(S\) a nonempty subset of active vertices, let \(W(S)\) be the number of right vertices seeing an odd number of slots from \(S\).

**Tiny supports (at most three inputs): enforce a forest.** With probability bounded below by a positive constant depending only on \(D\), this graph is simple and has no cycles of length four or six. One can use the fixed-girth bipartite theorem of [McKay, Wormald and Wysocka](https://doi.org/10.37236/1819). In the configuration formulation, the counts of cycles of lengths \(2,4,6\) (length two is a double edge) converge to independent Poisson variables with means \((D-1)^{2j}/(2j)\), \(j=1,2,3\). For completeness, fixed joint factorial moments come from disjoint cycles, giving the product of these means, and overlapping distinct cycles cost \(O(1/n)\): their union has more edges than vertices in an overlapping component; each fixed embedding with \(e\) edges has probability \(O(n^{-e})\).

On this event the graph on \(S\) and its neighbors is a forest for \(1\le s=|S|\le3\). It has \(Ds\) edges, so the number \(B\) of its right vertices is at least \((D-1)s+1\). Since every even positive degree is at least two, \(W(S)\ge 2B-Ds\ge (D-2)s+2\ge D\).

**Small supports: count occupied checks before counting parity.** For \(s\ge4\), if \(W(S)<D\), all \(Ds\) used slots lie in at most
\[
B=\left\lfloor (Ds+D-1)/2\right\rfloor
\]
right vertices. A fixed \(S\) sends its edges to a uniform \(Ds\)-subset of right slots, so the expected number of offending \(s\)-sets is bounded by
\[
\binom{r}{s}\binom{n}{B}(B/n)^{Ds}
\ \le\ C_D^s(s/n)^{(D-2)s/4}\qquad(4\le s\le\varepsilon n).
\]
Indeed \(B\le Ds\), and the elementary binomial upper bounds give a constant exponential in \(s\) times \((s/n)^{Ds-B-s}\); for \(s\ge4\), \(Ds-B-s\ge(D-2)s/4\). Take fixed \(\varepsilon>0\) small enough. Summing up to \(\sqrt n\) is \(o(1)\) by \(s/n\le n^{-1/2}\); the rest is \(o(1)\) by making \(C_D\varepsilon^{(D-2)/4}<1/2\).

**Macroscopic supports: the parity constraint pays exactly one entropy share per block.** For a fixed output parity vector, let \(X\) be uniform on the right-slot patterns compatible with that vector and having exactly \(Ds\) chosen slots. If there are none the count is zero. In any right block, the parity tells us any omitted coordinate given the other \(D-1\). For each of the \(D\) choices of omission the block entropy is bounded by the sum of the \(D-1\) retained marginal entropies. Averaging over the omissions, applying subadditivity over blocks, and then Jensen over all slots gives
\[
H(X)\ \le\ \frac{D-1}{D}\sum_{j=1}^{Dn}H(X_j)
\ \le\ (D-1)n\,h(s/n)
\]
where \(h\) is the binary entropy function. There are \(O_D(n^{D-1})\) prohibited parity vectors. As
\(\binom{Dn}{Ds}\ge 2^{Dn h(s/n)}/(Dn+1)\),
the expected count at size \(s\) is at most
\[
O_D(n^D)\binom{r}{s}2^{-n h(s/n)}
\ \le\ O_D(n^D)\frac{\binom{r}{s}}{\binom ns}
\ \le\ O_D(n^D)e^{-ms/n}.
\]
The last ratio is the probability that a uniform size-\(s\) set avoids the \(m\) frozen sites, equivalently a uniform size-\(m\) set avoids those \(s\) sites. For every \(s\ge\varepsilon n\), choose \(m=\lceil C'_D\log(r+2)\rceil\) to make the final sum over all those \(s\) tend to zero.

The small- and large-support exclusions both hold with probability \(1-o(1)\) in the unconditioned configuration model, so they can be imposed simultaneously with the positive-probability short-girth event. Every retained input row then has weight exactly \(D\) (no double edges), so the distance is exactly \(D\), not just a design bound; also no nonzero input maps to zero.

To make this a Las Vegas algorithm, sample and check girth, check rank, and use Gaussian elimination to test every nonzero output vector of weight less than \(D\) for membership in the code. There are \(O_D(n^{D-1})\) tests. The acceptance probability is bounded away from zero for each fixed \(D\). The constants and verifier are not intended to replace the very small explicit BCH encoders.

## Consequences and comparisons

* Hamming packing gives \(n-r\ge \lfloor(D-1)/2\rfloor\log_2 r-O_D(1)\). Thus the nonsystematic logarithmic order is sharp for **every** fixed \(D\ge3\), including high distances where the finite BCH witnesses and tetrahedral tensor were previously the useful constructions.
* The full matching contributes no dedicated systematic register. In the [systematic chart](slack_seminar_systematic_four_sparse_distance_four_exact_20261210.md), the exact eventual cost is \(r+\lceil(D-1)r/D\rceil\). With \(s\) named individual readings, separating the two blocks gives \(r+(D-1)s/D+O_D(\log(r-s+2))\), including bounded-size exceptional blocks. Incidence counting supplies the matching linear term.
* The shape distinction is exact: local forest growth handles the genuinely small patterns, entropy cancellation handles all macroscopic ones, and the \(O(\log r)\) fixed sites provide the uniform margin the square regular model alone does not supply. This general theorem does not give optimal constants or a fixed cyclic stencil.

## The same graph works over any fixed finite field or finite bank of fields

No random coefficients are needed. Let \(q=|\mathbb F_q|\) be fixed. Give every edge coefficient \(1\), and freeze the last \(m\) left sites as above. Support estimates are unchanged: any occupied output with exactly one incoming nonzero slot contributes a nonzero reading, so a low-weight word must still have at most \(B\) occupied outputs. In the union bound for small supports, multiply the displayed bound by \((q-1)^s\), which only changes \(C_D\) and the choice of \(\varepsilon\). The forest estimate likewise uses only the outputs of degree one.

For a macroscopic input vector let \(\mathbf s=(s_a:a\in\mathbb F_q)\) be its symbol counts after padding, with \(s_0=n-s\). Right incidence slots are uniform over all patterns with counts \(D\mathbf s\). In a fixed sum block the omitted value is determined by the other \(D-1\) values, so exactly the same entropy proof gives at most \(2^{(D-1)nH(\mathbf s/n)}\) compatible patterns for a fixed output vector. The multinomial denominator is at least \(2^{DnH(\mathbf s/n)}/(Dn+1)^q\) by the method-of-types bound. The number of prohibited output vectors is \(O_{D,q}(n^{D-1})\), and
\[
\#\{\text{inputs of padded type }\mathbf s\}\,2^{-nH(\mathbf s/n)}
\ \le\ \frac{\binom{r}{s}}{\binom ns}.
\]
Indeed on the left the input count is \(\binom r s\binom{s}{(s_a)_{a\ne0}}\), and \(2^{nH(\mathbf s/n)}\) bounds the full multinomial \(\binom n s\binom{s}{(s_a)_{a\ne0}}\) from above. There are only \((n+1)^q\) types, so \(m=C_{D,q}\log(r+2)\) again works. Rank, exact distance, and fixed-field polynomial-time verification follow as before.

For a finite bank of field sizes, choose \(m\) dominating the finitely many constants and take the union bound before conditioning on the shared positive-girth event. Thus one **unchanged integer 0–1 reading matrix** reaches distance \(D\) with logarithmic overhead in all those field realizations simultaneously. The small support certificate is literally the same marked neighborhood in all charts; only the entropy constants vary.

## Binary sharpening: \((D-1)\log_2 r+O_D(1)\)

One can use \(m=\lceil(D-1)\log_2 r+C_D\rceil\) in the binary theorem. This is a bound for this random construction, not a claim of the optimal coefficient in the sparse-code problem.

First apply the small-support union bound to **all** \(n\) left inputs, not just the active inputs; this changes no estimate. For supports with \(s\ge(1-\varepsilon)n\), if \(D\) is even, complementing every input preserves the output vector. The complement contains the \(m\) frozen slots and has size at most \(\varepsilon n\), so there is no offending input in this range with probability \(1-o(1)\). If \(D\) is odd, complementing complements every output. A complement on at most \(\varepsilon n\) inputs touches at most \(D\varepsilon n\) outputs, so the original output has weight at least \(n-D\varepsilon n\).

In the interior, away from any fixed small neighborhood of \(p=s/n=1/2\), the earlier block entropy bound has a uniform positive gap per even block. To see this, use the uniform distribution on slot patterns in the counting argument. Slots of an even block have equal marginal \(p_e\), the same across all even blocks, by symmetry, and \(p_e=p+O_D(1/n)\) because only \(D-1\) blocks at most can be odd. If an exchangeable even-parity block reached entropy \((D-1)h(p_e)\), the first \(D-1\) positions would be independent Bernoulli-\(p_e\) variables. The last would then have mean \([1-(1-2p_e)^{D-1}]/2\), which equals \(p_e\) only when \(1-2p_e\) is \(0\) or an endpoint of \([-1,1]\). On any closed interior interval away from \(1/2\), compactness gives a uniform strictly positive gap. The exponential saving then makes the expected count \(o(1)\) in this region, even without freezing.

It remains to treat \(|p-1/2|\le\delta\) for a sufficiently small fixed \(\delta>0\). Generate the right slots first as independent Bernoulli-\(p\) bits, then condition on their total being \(Ds\); this gives exactly the uniform slot pattern. The unconditioned probability of any specified block parity vector \(y\) is at most
\[
2^{-n}\exp\{n(2|p-1/2|)^D\}.
\]
Conditioning on the total multiplies this bound by at most a constant depending on \(D,\delta\). Indeed the unconditional total is binomial at its mean, so its point probability is bounded below by \(c_D/\sqrt n\). Given \(y\), the independent block weights each have two atoms two units apart with probabilities bounded below uniformly: use weights 0 and 2 on an even block, 1 and 3 on an odd block. Each block characteristic function then has magnitude at most \(\exp(-c'_D\sin^2 t)\); Fourier inversion bounds any point probability of the sum by \(O_D(n^{-1/2})\).

Summing over all \(O_D(n^{D-1})\) prohibited \(y\) and active input subsets, the central expected count is bounded by
\[
O_D(n^{D-1}2^{-m})\,
\mathbb E\!\left[\exp\{n(2|T/n-1/2|)^D\}\mathbf{1}_{|T/n-1/2|\le\delta}\right],
\qquad T\sim\mathrm{Bin}(r,1/2).
\]
This expectation is bounded uniformly. On the indicated interval, \((2|p-1/2|)^D\le 2^D\delta^{D-2}|p-1/2|^2\). Use
\(n|T/n-1/2|^2\le 2(T-r/2)^2/n+m^2/(2n)\)
and take \(\delta\) so the coefficient of \((T-r/2)^2/n\) is less than \(1\). The binomial tail bound \(\Pr(|T-r/2|\ge x)\le 2e^{-2x^2/r}\) integrates to a constant, while \(m^2/n=o(1)\). Choose the additive constant \(C_D\) so this final expected count is smaller than half the limiting short-girth probability. The other ranges have expected count \(o(1)\), leaving positive acceptance probability and completing the sharper proof.
