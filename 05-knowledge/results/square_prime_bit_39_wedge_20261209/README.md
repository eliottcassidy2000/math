# One actual high bit at squares, through the 64–39–20 wedge

**9 December 2026.** The literal highest bit of the **integrated** residue suffices at perfect squares, even with a logarithmically smaller power-of-four modulus. Separately, a marked \(8\times8\) address chart gives exact common refinements for the \(39\)-state and aliquot-20 interfaces. It shows precisely where a metagraph observer fails to distinguish the same half-turn that doubled arithmetic shadows forget. These are reformulations and finite gluing constructions, not a proof that the prime bit is eventually zero. [Executable check](replay.cjs).

Inputs: [integrated moving-modulus overlap](../rh_discrete_residue_bit_overlap_20261209.md), [unsmoothed square checkpoints](../prime_counting_missing_bit_20261209/README.md), [rational prime baseline](../prime_half_trace_dyadic_gluing_20261209.md), [one-eighth wedge](../eighth_wedge_xor_octonion_schoenfeld_20261206/README.md), [39-state conditional decoder](../guarded_ternary_collatz_reciprocity_998001_20261209/README.md), [the 64/20/10 marked first-return clock](../aliquot_20_metagraph_10_radix9_64_first_return_20261209.md), [paired tiling matrices](../quarter_traces_94_tiling_edge_seams_20261209.md), and the [Pell and \(\sqrt2\) pseudo-doubling models](../sqrt2_splitting_recursion_integral_cyclotomic_defect_20261209.md).

## 1. The literal top bit of the integrated residue, at squares

Let \(U(n)=\sum_{p\le n}(n-p)\) and use the all-rational baseline \(Q\) from the prior session, with \(|Q(n)-\operatorname{Li}_2(n)|<4\), \(\operatorname{Li}_2(x)=\int_2^x dt/\log t\). Take
\[
 B(n)=\sum_{t=2}^{n-1}Q(t),\qquad D(n)=B(n)-U(n),\qquad
 F(x)=\int_2^x(\operatorname{Li}_2(t)-\pi(t))\,dt.
\]
Since \(U(n)=\sum_{t=2}^{n-1}\pi(t)\), this is an exact integer area comparison. \(D(n)=F(n)+O(n)\). One can instead use the [upper rational enclosure](../rh_discrete_residue_bit_overlap_20261209.md) of the reference integral, which costs only \(O(1)\) at the endpoint. Both versions give the same equivalence.

Let \(m\ge2\), and \(M_m\) be the first power of four **strictly above** \(2^{20}m^3\). Then
\[
 \boxed{\quad\mathrm{RH}\ \Longleftrightarrow\
 (D(m^2)\bmod M_m)<M_m/2\quad
 \text{for every sufficiently large }m.\quad}
\]
The right side is the highest individual bit being zero, not the NOR of several high bits used in the earlier quartic mesh result. It is also distinct from the earlier unsmoothed square test.

In fact one can use the **first power of four above \(4m^3/\ell(m)\)**, with the rational monotone log interpolant
\[
 \ell(m)=k+(m-2^k)/2^k,\qquad k=\lfloor\log_2m\rfloor.
\]
This is a logarithmic saving in modulus. All threshold comparisons are integer comparisons after clearing \(2^k\). Unlike a raw bit-length denominator, \(m^3/\ell(m)\) does not drop at dyadic boundaries: it is continuous there, with positive derivative on each dyadic interval since \(3\ell(m)>m/2^k\).

**Forward.** Under RH, [Johnston's Lemma 2.6](https://arxiv.org/html/2201.06184#S2) bounds the integrated \(\psi(t)-t\) by \(0.08x^{3/2}\) in absolute value. Unconditionally \(\psi(t)-\theta(t)=(1+o(1))\sqrt t\): the leading term is \(\theta(\sqrt t)\) by the PNT, and the higher powers are \(O(t^{1/3}\log^2 t)\) by elementary counting. Thus the integrated \(\theta(t)-t\) lies between \((-2/3-0.08+o(1))x^{3/2}\) and \((-2/3+0.08+o(1))x^{3/2}\) under RH. Partial summation to \(\pi-\operatorname{Li}_2\) divides that leading term by \(\log x\); the error is \(O(x^{3/2}/\log^2 x)\). Specifically write \(G_1(t)=\int_2^t(\theta(u)-u)du\); integrating the prime partial summation formula by parts leaves \(G_1(x)/\log x\) plus integrals bounded by a constant times \(x\int_2^x t^{-1/2}/\log^2 t\,dt+O(x)\). Therefore eventually \(0<F(x)<x^{3/2}/\log x\), with positive margin at least a fixed multiple of \(x^{3/2}/\log x\). The same scale holds for \(D\). It fits in \([0,M_m/2)\) even for the smaller modulus, since \(\ell(m)\sim\log_2m\).

**No-wrap converse.** The unconditional PNT gives \(Q(t)-\pi(t)=o(t/\log t)\). Hence successive square values of \(D\) differ by \(o(m^3/\log m)\). At fixed modulus the accepted residue band \([0,M_m/2)\) cannot change its integer sheet. At a switch \(M\to4M\), write the two values as \(qM+r,\ q'4M+r'\) respectively. Eventually the change has absolute size \(<M/8\); the integer \(4q'-q\) then belongs to \(\{-2,-1,0\}\) because \(0\le r<M/2,\ 0\le r'<2M\). Thus nonzero \(|q|\) strictly decreases at each switch and zero persists. There are infinitely many switches and, for either scale, eventually no skips of a radix-four level. All sufficiently late accepted square values are consequently genuinely nonnegative, not signed aliases.

Between adjacent squares \(a,b\), \(U(x)-V(x)\), with \(V(x)=\int_2^x (x-t)\,dt/\log t\) and \(U(x)=\sum_{p\le x}(x-p)\), has second derivative in the sense of measures bounded below by \(-1/\log a\). Subtracting its chord bounds it above by \((b-a)^2/(8\log a)\). Thus the integer comparator gives \(U-V\le O(x)\) everywhere eventually (the endpoint error is \(O(x)\)); the upper rational enclosure gives \(O(x/\log x)\). [Johnston's off-line oscillation argument](https://arxiv.org/html/2201.06184#S3) has a positive excursion of order \(x^\kappa\) for some \(\kappa>3/2\) if RH fails. Both bounds contradict it. This proves the literal square top-bit version without the four-high-bit acceptance predicate required by the much thinner quartic-mesh result.

The original \(2^{20}=4^{10}\) is only a ten-digit calibration of the modulus, not a consequence of the aliquot clock. For that original scale \(M_{4m}=64M_m\) exactly. Individual doubled steps \(m\mapsto2m\) jump either one or two radix-four places, totaling three across the two steps. The \(\sqrt2\) midpoint on the *square-root* rail is literal: with \(j=\lfloor\sqrt{2m^2}\rfloor\), \(0\le2m^2-j^2<2\sqrt2\,m\). This gives a legal integer square address near the half-step \(m^2\to2m^2\to4m^2\). Pell solutions \(j^2-2m^2=\pm1\) give a one-unit near-match on the appropriate side, but their sparse subsequence does not supply the above overlap guard.

## 2. Exactly which bit the doubled shadows miss

At a modulus \(M\) put \(S=B+U\) and \(D=B-U\). The read \((S,D)\mapsto(S+D,S-D)=(2B,2U)\bmod M\) has kernel \(\{(0,0),(M/2,M/2)\}\). The nonzero kernel swaps the highest bits of both coordinates. The marked half-sum/difference reads the true bit *before* reduction. The unnormalized sum/difference matrix squares to \(2I\) and scales Euclidean length by \(\sqrt2\), while its integral image has index 2. This is the archived pseudo-doubling with an exact seam, not a license to move the square knots by a real factor without checking the gluing.

A common address chart makes the half-turn literal. Take the lower two bits of each coordinate, \(u,v\in\{0,1,2,3\}\), and its unknown top bit. Code \((u,a)\) as \(u\) for \(a=0\) and \(7-u\) for \(a=1\), and similarly for the second coordinate. Simultaneously toggling both top bits is now exactly the central reflection \((r,c)\mapsto(7-r,7-c)\), i.e. **complement all six bits**. The \(4\times4\) folded quarter keeps the sixteen ordered pairs \((u,v)\). Allowing transpose leaves the ten \(D_4\) orbit types. On the \(8\times8\) square the one-eighth wedge has six off-wall cells and four half-weight wall cells, total eight. A quarter has sixteen cells; an order-five tiling has six free bits and hence 64 presentations. These are different uses of “64”, not a claim that a \(4\times4\) square has 64 matrix entries.

Under the archived marked schedule, complement is \(+32\) on the 64-tick radix-nine Gray clock, and \(+10\) on the selected 20-step return. The latter is the antipodal half-turn \(u\mapsto-u\) on the order-20 orbit of \(2\bmod41\). Thus the arithmetic lost bit can be **represented** by the very involution the aliquot-marked clock realizes. The 20-step chart is a first return, not a deterministic factor of the uninterrupted 64-clock. No dynamical distribution of the prime bits is inferred from this chart or from \(\sigma(20)=42\).

## 3. Where the 39-state interface does and does not recover it

Use chord positions \(13,14,15,24,25,35\); the \(39\)-state joint output comprises the three reversal-pair loads \((0,5),(1,4),(2,3)\) and the actual merged tournament node. The **ordered folded quarter plus this output determines all 64 masks** in every signed coordinate layout (permute the six positions and optionally flip each). Indeed a single row or column reflection changes three bits, hence flips total parity and cannot preserve the loads. A double reflection complements all six, and can preserve the loads only at the all-central load \(111\). There it flips the parity of the three side choices, taking the Hamilton-count-9 center to the count-5 or count-13 center or vice versa. Thus even that pair is separated by the actual marked report. This is a recovery theorem, not just a comparison of cardinalities.

If one forgets the ordered quarter by folding to the eighth wedge, exact enumeration over \(6!\cdot2^6=46{,}080\) signed coordinate layouts gives these sharp minimum joint report sizes:

| Paired readings | Minimum joint states |
|---|---:|
| 39-state load and merged-node report + ordered quarter | 64 |
| same 39-state report + eighth-wedge orbit | 52 |
| actual merged node + eighth-wedge orbit | 40 |
| actual 20-state complement-line boundary + eighth-wedge orbit | 26 |

For the row/column pairing aligned to the three reversal pairs (low-to-high slots \(0,1,2,5,4,3\)), the 52 optimum has four diagonal orbit types with four joint reports each and six off-diagonal orbit types with six each. The exhaustive procedure is finite and direct: form the ten merged classes by minimizing the labelled adjacency code over the 120 permutations and converse; evaluate their inherited reports on all masks; then form the joint labels in every layout. The first line also has the analytic proof above. The other optima do not assert minimality among arbitrary nonlinear codecs.

The ten actual merged nodes alone distinguish the two sheets on **28 of 32 complement pairs**. Their four blind pairs, in the displayed bit order, are \(6\leftrightarrow57,\ 14\leftrightarrow49,\ 20\leftrightarrow43,\ 28\leftrightarrow35\). The boundary-20 report alone forgets the sheet on *every* pair because it explicitly sorts the two endpoints. The 39-state report always distinguishes complement (different loads unless \(111\), and different node at \(111\)). This is the exact conditional rule behind “one missing bit”: once the ordered coarse address and the two-sheet ambiguity are given, the metagraph node substitutes for the bit except on those four pairs. It does not compress arbitrary unknown board data or give a bound on a prime residue.

The analytic and finite sides therefore share a specified mechanism: remove a synchronized half-turn only after identifying how to read it on the actual overlap. The square-knot theorem says what the real arithmetic bit would prove. The tiling charts say which records could even see that choice. A geometric absolute shtuka would still need to supply the transport realizing those reads and a global estimate forcing the analytic one.
