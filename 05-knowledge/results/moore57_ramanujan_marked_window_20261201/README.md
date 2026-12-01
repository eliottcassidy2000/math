# A Ramanujan cut that cannot extend to a Moore graph

**2026-12-01.** The new obstruction is a *marked* nonbacktracking spectral window for partial matching boards. An explicit triangle- and square-free cross panel is Ramanujan and passes the previous determinant-square filter, yet cannot be completed. The rejection can be compressed to 2,142 actual contacts and one integer vector. No existence or nonexistence theorem for the degree-57 Moore graph follows.

## Provenance and the compression question

The repo's [Ihara–Mizuno–Sato session](../ihara_mizuno_sato_marked_heights_20261130/README.md) separates unmarked prime-cycle counts from Hamiltonian paths and shows the value of marking contacts. Its [Størmer/Ramanujan comparison](../chanpak_stormer_ramanujan_20261118/README.md) keeps Ramanujan-prime targets distinct from tournament observables. Several compression threads suggest different tests: the [lossy metagraph score codec](https://github.com/eliottcassidy2000/math/commit/464f59eb5aaee87e2b345ebe9bc3e7893879bb13) compresses by a coarse observable; the [four-vertex exterior reader](../live_exterior_reader_20261116/ANALOGIES.md) separates two indistinguishable unmarked profiles by one marked query; the [partial-spread port work](../session87_four_vertices_enumeration_20261028/BLOCK_COMPRESSION.md) asks how few actual observations suffice; and the [switching-boundary recurrence](../session250_sixteen_20261110/geometry/SWITCHING_BOUNDARY_RECURRENCE.md) replaces full edge support by boundary data. Here there is an exact analogue of the latter two: a probe on a small subset of ports gives a rejection certificate for an entire Moore completion. This is also a squared norm of transported data, analogous to the older [metagraph current readout](https://github.com/eliottcassidy2000/math/commit/35900f5184070c671727ac058aaa8a5d20d82f02), but it is not an electrical resistance.

## 1. The relative Ihara factor freezes the unmarked data

A degree-57 candidate has 57 branches of 56 leaves at every root. The leaf graph \(B\) is a 56-sheeted regular cover of \(K_{57}\), with a perfect matching on each base edge. The branch-constant modes are exactly the base adjacency spectrum \(56,-1^{(56)}\). The zero-sum complement has eigenvalues \(7^{(1672)},(-8)^{(1463)}\) by the [rooted identity](../moore57_branch_rank_and_binary_code_20261201/README.md).

The [Ihara–Bass determinant](https://sites.math.rutgers.edu/~zeilberg/mamarim/mamarimPDF/bass.pdf) therefore gives the exact relative reciprocal zeta
\[
 \frac{Z_{K_{57}}(u)}{Z_B(u)}
 =(1-u^2)^{84645}(1-7u+55u^2)^{1672}(1+8u+55u^2)^{1463}.
\]
The exponent is the difference between edge-minus-vertex counts of the cover and base. Both nontrivial quadratic factors have their roots on \(|u|=1/\sqrt{55}\). This statement concerns the undirected leaf graph, not tournament Hamiltonian counts or the classical Riemann hypothesis. At lengths 5 through 9 the nonbacktracking trace counts simple cycles after dividing by \(2k\), since the two closed subwalks around a repeated vertex would each have length at least 5. The first two values are 53,089,344 pentagons and 2,389,839,760 hexagons among the leaves alone; the recurrence is replayed through 9.

There is a direct marked version of the compression. For each primitive, oriented nonbacktracking base cycle \(w\) modulo rotation, let \(\pi_w\) be the permutation obtained by transporting a sheet around \(w\). A permutation orbit of length \(\ell\) gives one primitive lifted cycle of length \(\ell|w|\) above that base cycle. Thus the relative factor is the product over \(w\) of
\[
 \frac{\prod_{\mathcal O}(1-u^{|\mathcal O||w|})}{1-u^{|w|}}.
\]
This records the sum of all the sheet responses, not which \(w\) supplied them. It shows exactly what is forgotten by an unmarked zeta. The test below goes in the other direction and keeps a particular cut and address probe.

## 2. The Moore window is stricter than the Ramanujan circle

On the real branch-zero spaces for a cut, write the full leaf operator as
\[
 \begin{pmatrix}X&C^{\mathsf T}\\ C&Y\end{pmatrix}.
\]
The [paired-channel identity](../moore57_information_transport_20261201/README.md) gives
\[
 225I-4C^{\mathsf T}C=(2X+I)^2\succeq0.
\]
Consequently every nonconstant singular value \(\sigma\) of the cross panel has \(\sigma^2<225/4\). Indeed equality would give the nonintegral rational eigenvalue \(225/4\) of an integer matrix, which is impossible. This tests the **sign of every eigenvalue of the square candidate**, not merely the determinant. A nonsquare determinant and a negative quadratic form are distinct rejection tests.

For a three-versus-54 cut the bipartite degrees are 54 and 3. On a nonzero singular pair, the corresponding Ihara–Bass factor is \((1+53u^2)(1+2u^2)-\sigma^2u^2\). In terms of two-step nonbacktracking eigenvalues \(\mu\) the equation is
\[
 \mu^2+(55-\sigma^2)\mu+106=0.
\]
A conjugate pair on the nonbacktracking circle \(|\mu|=\sqrt{106}\) can still fail Moore completion: it must additionally satisfy \(\Re\mu<5/8\). In general the Ramanujan upper bound [for biregular graphs](https://arxiv.org/abs/1304.4132) is \(\sqrt{53}+\sqrt2\) for \(\sigma\), not \(15/2\). The two restrictions are genuinely different.

## 3. An explicit separation, with a small certificate

Use slots in \(\mathbb Z/56\). The three selected branches send slot \(x\) into each opposite branch \(t\) by adding respectively
\[
 0,\qquad t,\qquad 2t+[t\ge28] \pmod{56}.
\]
Take \(t=0,\ldots,54\) except 31. The three pairs of missing relative shifts are \(\{31,55\},\{7,55\},\{28,32\}\), respectively. Thus each of the 54 used relative shifts on each pair is distinct. This gives no squares; the cross part is bipartite and no new triangle or square arises when adjoining the fixed radius-two tree, because a perfect matching cannot give two leaves of the same branch a common outside leaf. This is a counterexample to sufficiency of the old tests, not a symmetry assumption on genuine candidates.

On the branch-zero space, \(\Gamma=C^{\mathsf T}C\) has diagonal blocks \(54I\) and off-diagonal blocks minus the two missing shift operators. An operator row has two such off-diagonal blocks, each of norm at most 2. The spectrum therefore lies in \([50,58]\), well within even the two-sided nonzero biregular Ramanujan range \([55-2\sqrt{106},55+2\sqrt{106}]\) for squared singular values. Base constants contribute only the top singular value \(\sqrt{162}\) and zeros. The uniqueness of the top value also gives connectedness. However on the character of order eight, the two missing shift sums from the first branch have modulus 2, and the remaining missing shift sum is zero. This yields a squared singular value \(54+2\sqrt2>225/4\), hence nonextendibility. Its two-step nonbacktracking pair is on the correct circle but has \(\Re\mu=(-1+2\sqrt2)/2>5/8\).

The determinant-square test genuinely passes. The real sign character has square-candidate block with diagonal 9 and off-diagonal entries \(-8,-8,+8\) (up to branch gauges). The determinant is 25. Every other nontrivial character pairs with its inverse; their blocks transpose and have equal determinants. Choosing one determinant per pair gives a Galois invariant algebraic integer because the unordered pairs are Galois stable and the within-pair determinants coincide. Thus the whole determinant is 25 times an integer square. It is nonzero, since \(225/4\) cannot be an eigenvalue. In contrast to the earlier mod-11 example, there is no nonsquare determinant residue to find.

**Only 2,142 actual contacts suffice.** Write \(w(x)=1\) on \(x=0\bmod8\), \(-1\) on \(x=4\bmod8\), and zero otherwise. First the zero-sum test \((w(x),-w(x-1),-w(x-1))\) has squared input norm 42 and squared transported norm 2,380, so the square-candidate quadratic form is \(-70\). To make the rejection sparse, take
\[
 f=(2w(x),-w(x-1),-w(x-1))
\]
and retain the destinations of its nonzero sites only, in the 51 opposite branches other than \(t=7,39,47\). There are 14 nonzero slots in each input branch, hence \(3\cdot14\cdot51=2142\) marked contacts. The squared norm of \(f\) is 84; already the observed output has squared norm 4,732. Those coordinates cannot change when more contacts are added: all sources with nonzero weights have their destinations fixed in those 51 branches. Unobserved branches add nonnegative energy. But \(225\cdot84-4\cdot4732=-28\), so no completion can satisfy the same Moore window. This is a rejection certificate on an incomplete matching table, not an estimate from a simulated or fully specified host.

The window also has a precise blind spot. Suppose a translation panel extends to a 56-column array with each pairwise relative shift taking every group element exactly once, and then two columns are removed. On every nontrivial group character the full Gram matrix before removal is \(56I\) (zero off-diagonal character sums). Deleting the two columns subtracts two positive semidefinite rank-one forms. Thus such a three-versus-54 panel has \(\Gamma\preceq56I\). In particular the [earlier \(\mathbb F_7\times\mathbb F_8\) three-branch panel](../moore57_information_transport_20261201/README.md) passes the new window even though its three-way unused-triangle test rejects it. Pairwise difference completion and literal Moore contact completion are different operations.

## Next test

Treat a candidate board as a set of physical contacts, not as an already-chosen Fourier model. For any finitely supported zero-sum probe, score the fixed portion of its boundary transport. A strict excess rejects the entire extension domain. The explicit probe here is periodic because that makes the counterexample transparent, not because all probes or candidates must be periodic. The next meaningful test is to find overlapping small probes whose total forced output energy gives such a violation independent of the contact choice. Ramanujan expansion alone, an unmarked zeta, and a determinant square alone do not give that.

Run `node replay.js` for the exact shifts, determinant residues, full and sparse integer witnesses, and nonbacktracking cycle counts.
