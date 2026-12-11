# The discounted CRT construction transfers finite cover LPs

[Weil's middle-level CRT gadget](https://github.com/eliottcassidy2000/math/commit/f78a7032d5e2673ead857751f6a1c5427e196e9f) realizes a clique Turán density. There is a finite-template version: arbitrary prescribed rows, even of mixed sizes, have both their integral and fractional cover costs carried to the CRT construction. The same theorem therefore applies to tournament subtournament decks and to Walsh-zero covers.

## Template and statement

Fix a nonempty family H of subsets of a finite vertex set V, each of size at least ℓ≥1. A gate is an ℓ-subset of a row. Write τ and τ* for the usual unit-cost integral and fractional optima with constraints sum_{L⊂e} w_L≥1 for e∈H. Replace every vertex by m independent clones; install every transversal lift of each row. Use one marked residue on a separate prime axis for every clone. Choose distinct primes larger than 2m|V|+D+1, let P be their product, and take D=floor(sqrt(m)), with m≥2. In the complement of the periodic base keep:

1. One all-marked atom of width δ₀=1/P.
2. D period-P atoms in each exact-mark cell for an ℓ-gate of the clone shadow, of total width δ₁=D/P per gate.
3. One period-Pq private atom in each exact-mark cell for a clone row, of width η=1/(Pq). Take q a new prime with q>m² times the number of clone rows. If a row has size ℓ, choose its private atom outside the D middle atoms; each such cell has spare period-P residues.
4. The no-mark cell, of width ≥1/2 by the union bound.

Use the [divisor-gate version of the pointwise first-hit criterion](https://github.com/eliottcassidy2000/math/commit/c3000260ab8d601e75fca58c8ea3376cf3460563), where gates include the unit and all marked subproducts dividing an available row. A gate on a nonempty mark set S costs
\[
c(S)=\delta_0+\delta_1 d_\ell(S)+\eta d_H(S),
\]
where the two counts are the clone-shadow gates and clone rows containing S. Each private atom requires the cover constraint for its own clone row. This is also sufficient pointwise, since every chosen divisor of a row hits every address in that row. No divisor level is prohibited.

Normalize the two optimum bills by \(m^\ell\delta_1\). Then
\[
 \tau\le \frac{\operatorname{IP}}{m^\ell\delta_1}
 \le (1+D^{-1}+m^{-2}/D)\tau,\qquad
 \tau^*\le \frac{\operatorname{LP}}{m^\ell\delta_1}
 \le (1+D^{-1}+m^{-2}/D)\tau^* .
\]
These hold for sufficiently large m at fixed template. In particular the ratio converges to τ/τ*; this is a finite encoding, not a density theorem for Erdős #25.

## Proof by one-clone sections

For the upper bounds give every lift of each template gate its template weight. A single lifted row sees one lift of every gate in its template row, so this is feasible. Each lifted gate costs at most δ₁+δ₀+m⁻²δ₀.

For the lower bounds choose independently one clone from each vertex. Let a gate survive if all its coordinates are chosen. Each template row has one lifted row on that section; every gate covering that lifted row survives. Translate each surviving gate into template gates, copying its weight to each assigned gate:

- If its size s is at most ℓ, insert every shadow ℓ-extension of its projection. For a surviving gate contained in a row, at least one such extension lies in that row. If there are k extensions, its expected number of insertions is \(m^{-s}k=m^{-\ell}d_\ell(S)\).
- If s>ℓ, insert any one ℓ-subset of its projection. Every row covered by this gate contains that subset. Its expected number of insertions is \(m^{-s}\le m^{-\ell}\delta_0/\delta_1\), since D≤m.
- If the unit is used, insert the entire template shadow. The shadow size is fixed while its available cost allowance \(c(1)/(m^\ell\delta_1)\) tends to infinity.

For any section this is a feasible template cover; for integer weights take the union, and for fractional weights sum contributions. In either case the expected cost is at most the original bill divided by \(m^\ell\delta_1\), since every insertion has been paid for by the corresponding CRT atom count. This proves both lower bounds and does not require a row-transitive group, an asymptotic Turán argument, or equal row sizes.

## Two dictionary entries

**Tournament metagraph.** Take rows to be the copy vertex sets of an [A000568](https://oeis.org/A000568) type and take ℓ=2. Selecting pairs of vertices is selecting arcs of the ambient tournament, but this only hits the chosen induced types (it need not hit every directed cycle). For example, start from the reverse total order on 0,1,2,3,4, flipping 04 in T and flipping both 04 and 02 in U. Both score multisets are 1,1,2,3,3 and both have three cyclic triples. The cyclic triples in T are 014,024,034, all hit by 04. The triples in U are 012,014,034; the first and last share no pair, and 01 and 04 cover all three. Thus \((\tau,\tau^*)\) is (1,1) versus (2,2), so the normalized CRT bill detects something both the scores and the unmarked triangle count forget. For the cyclic tournament on five vertices (arcs i→i+1,i+2 mod 5), each cyclic triple has two length-two arcs and one private length-one arc. The length-two arcs give the edges of a C5 on the five triple constraints. The optima are \(3\) and \(5/2\): use an edge cover of C5, or put weight 1/2 on each length-two arc, and charge 1/2 to each triangle in the dual. This gives a concrete 3→5 example: a lone cyclic triple has gap 1, and the five-cycle of triple constraints has gap 6/5.

**Three-read Rule 30–Nim.** In the [width-eight three-read problem](https://app.slack.com/archives/C0CR5PHT4LR/p1796975287549349), take vertices to be nonzero field weights and, for each nontrivial Walsh mode, take its row to be the set of weights with a zero single-row factor. Drop already killed modes if a prescribed base bank is held fixed. For independent starting rows and no refresh, joint uniformity is precisely hitting every row. With ℓ=1 the finite CRT bill transfers the exact minimum distinct-weight bank and its fractional relaxation in the limit. Empty killer sets are infeasibility certificates, not rows to discard. The equivalence is at the incidence level; it does not identify the underlying dynamics with an arithmetic progression.
