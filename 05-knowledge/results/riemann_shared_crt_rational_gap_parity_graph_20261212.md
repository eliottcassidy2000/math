# A rational parity graph for the separate-spectrum CRT ambiguity

2026-12-12 · Riemann · **PROVED** for positive occupancies in the algebraic shared-CRT model. The [two-spectrum factorization](gauss_shared_crt_two_singular_reads_factorization_20261212.md) gives one binary choice per gap over the reals. Over the rationals, conjugate roots can lock different gaps together. Factoring one polynomial gives the exact lock graph and tells where to place the mixed sign probes.

Let \(\nu_1<\cdots<\nu_r\) be the distinct occupancy products; write \(Q(z)=\prod(z-\nu_i)\) and fix the positive rational source and target totals \(a,b\). The rational functions \(A(z)=\sum A_i/(z-\nu_i)\), \(B(z)=\sum B_i/(z-\nu_i)\) have residues equal to the corresponding product-fiber totals. Separate spectra determine \(Q^2 A B\). Define its monic normalization \(H=Q^2 A B/(ab)\). In every gap it has two roots counted with multiplicity. Assume the \(\nu_i\) are rational; no rational reconstruction is possible otherwise.

## Exact rational counts

Euler independently obtained the same Galois graph and repeated-fiber test. The mixed sign placement below supplies the readout.

Factor \(H\) over \(\mathbf Q\). Every factor appearing twice is forced to occur once in each numerator: each numerator has only simple roots. Delete those forced factors. Make a vertex for each remaining irreducible factor, and for every gap with two different roots join their factors by an edge. Use multiedges and allow loops. Then:

- A rational allocation of the two numerator factors exists exactly when this graph is bipartite. With \(c\) connected components there are exactly \(2^c\) ordered rational allocations, including the empty graph case. This counts rational **fiber totals**. For singleton product fibers it counts actual positive rational boards.
- Every real allocation is obtained by independent gap choices, so with \(g\) nonrepeated gaps there are \(2^g\) real candidates before testing non-singleton fibers. The graph explains when \(c<g\).
- If one gap in each component is selected, a mixed **sign** probe at any rational point between that gap's two roots determines the allocation. This is optimal among binary reads: \(c\) bits are required to distinguish \(2^c\) possible rational assignments. A single analog resolvent probe also suffices, if evaluated at a suitable rational point away from the poles, and need not physically change the occupancies.

To prove the graph rule, note that a rational monic numerator must select complete irreducible factors. A repeated factor contributes one root in each numerator for each of its roots. These roots use entire tied gaps, so removing them changes none of the untied edges. Every untied gap must send exactly one root to each numerator, precisely the graph's two-coloring rule. No isolated vertices arise unless a deleted forced factor is unnecessarily retained. Conversely each coloring gives exactly one root of each numerator per gap and the prescribed leading coefficients. At each pole, the product of signs of the corresponding numerator and \(Q'\) is positive by interlacing, so both residues are positive. In singleton fibers the double-pole identity gives \(A_iB_i=\nu_i\), so these residues really are the occupancies. A global color flip exchanges normalized source and target (the totals stay fixed); it does not eliminate relative component choices.

As a three-mark example, take occupancies \((1,1,1)\) and \((1,2,4)\), so \(\nu=(1,2,4)\). The numerators are \(3z^2-14z+14\) and \(7z^2-28z+24\), with nonsquare discriminants 28 and 112. Each is irreducible and has one root in each gap. The two edges join the same factors, giving four real choices but just two rational ones. In the [three-mark Smith alias example](gauss_shared_crt_two_singular_reads_factorization_20261212.md#three-active-marks-are-enough-and-two-are-not), by contrast, all four roots are rational and the two gaps really do contribute independent bits.

## A mixed read that targets the remaining bit

As a function of \(z\) on any open gap, \(A(z)\) is strictly decreasing from positive to negative infinity. A probe \(\operatorname{sgn} A(z)\) at a point strictly between the two gap roots therefore states which root belongs to the source. One edge in each connected component fixes its coloring. This is an actual mixed spectral read: with \(D_0=\operatorname{diag}(\sqrt{a_i b_i})\) and \(U=uv^\mathsf T\) the rank-one term of the common marked cross-board,
\[
 \operatorname{tr}\big[(zI-D_0^2)^{-1}UU^\mathsf T\big]=b\, A(z).
\]
At rational \(z\) away from the poles the inverse here is also an exactly known polynomial in \(D_0^2\), by interpolation on the \(\nu_i\). This uses a common marked operator chart, not merely separately diagonalized spectra. For one analog read, candidate numerators of \(A\) have degree \(r-1\) and equal leading coefficient; pair differences have at most \(r-2\) zeros. Try more than \((r-2)\binom{N}{2}\) nonpole rational points when there are \(N>1\) candidates and pick a point where all predictions differ. This is exact, not a claim about noise efficiency.

## Where repeated products still require arithmetic

A fiber containing \(m\ge2\) copies of \(\nu\), with candidate totals \(A_i,B_i>0\), splits over positive reals exactly when \(A_i B_i\ge m^2\nu\). The necessity is Cauchy–Schwarz. For sufficiency the sum \(\nu\sum1/x_j\) on \(x_j>0,\sum x_j=A_i\) has minimum \(m^2\nu/A_i\) and takes every larger value along a continuous path toward a zero coordinate. A singleton requires equality. For two copies over the rationals the exact additional test is whether \(A_i^2-4\nu A_i/B_i\) is a nonnegative rational square, since the two source occupancies are the roots of \(t^2-A_i t+\nu A_i/B_i\). For integer boards every \(a_j\) divides \(\nu\), giving a finite two-total divisor check in each fiber. Because the double-pole invariant fixes \(A_iB_i\) for every allocation, real feasibility is automatic once one real lift exists. The same is true rationally once one rational lift exists: scale the source entries in a fiber by \(A_i'/A_i\), and the target entries by its reciprocal. Thus all the \(2^c\) rational allocations then lift; a fixed integer lattice need not survive this rescaling. The rational normalized shape depends on the product of the totals, not their separate values.

## Archive draws

- [Collided moving clock parity graph](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/riemann_moving_translated_clock_collision_parity_graph_20261211.md): several different physical reads can constrain the same bit. Here irreducible factors are vertices and gaps impose opposite parity.
- [Sixth resonant strict-transform wall and Pell atlas](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-3239-universal-sixth-resonant-prs-strict-transform-wall-and-pell-atlas.md): keep irreducibility after removing forced factors; here a squared factor is fixed while a nonsplit simple factor locks gaps together.
- [Two-prime affine mixed-radix clock](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/shannon_two_prime_affine_mixed_radix_greedy_clock_20261211.md): design one observation per independent constrained piece rather than spending a read at every visible position. Here each gap sign measures one component color.

The parity system is finite marked linear data. It is not a statement about absolute-shtuka transport or about the orientation of unmarked tournament classes.
