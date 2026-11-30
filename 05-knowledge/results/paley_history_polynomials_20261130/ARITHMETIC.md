# Two cycle histories above one quotient triangle

**PROVED.** Independent rotations of substituted tournament vertices give a congruence for the full odd-cycle packing polynomial. Its first term that depends on the quotient tournament distinguishes one long cycle from many disjoint triangles. Every integer specialization of the cycle-count variable erases this distinction to the precision of the congruence.

We inherit the [seven-site Paley fixed packings](../chanpak_fano_square_compression_20261118/SEVEN_SHEETS.md), the [cyclic coordinate models at widths 11 and 23](../frozen_flow_torus_knots_prime_codes_20261130/README.md), and the [Farey flip whose cycle polynomial gains two on specialization](../chanpak_absolute_cycle_packing_zeta_20261128/README.md). The hostile example from the [fixed-point instruments study](../../hypotheses/HYP-3817-fixed-point-instruments-must-be-built-from-the-group-action.md) is that spectral equality can survive a change in stabilizer. Here the additional datum is the subgroup fixing the successor map on the used vertices of a cycle packing.

For a tournament \(T\), let \(P_T(z,w)=\sum z^{k}w^{s}\) over unordered packings of \(k\) disjoint directed odd cycles using \(s\) vertices. Lengths are at least three, and the empty packing contributes one. The ordinary Hamiltonian path count is \(P_T(2,1)\). [Grinberg and Stanley](https://arxiv.org/abs/2307.05569)

## Exact fixed-point recursion for ordinary path counts

Let \(Q\) have \(m\) vertices and substitute translation-invariant tournaments of one odd prime width \(p\) and orient the arcs between blocks as in the quotient. Rotate every block by one in its chosen coordinates, obtaining a single automorphism \(g\) of order \(p\). Write \(\mathcal C_2(T)\) for packings of odd directed cycles with each cycle colored by a sign. Then there is an explicit bijection
\[
       \mathcal C_2(L)^g\ \longleftrightarrow\ \mathcal C_2(Q)\times\mathbb F_p^m,
       \qquad
       |\mathcal C_2(L)^g|=p^m H(Q).
\]
Thus one can recover the exact ordinary Hamiltonian count of an arbitrarily large quotient from the fixed points upstairs. The action on actual Hamiltonian paths is free, since a fixed ordered spanning list fixes every vertex. The underlying cycle-color count is the side of the Rédei–Berge identity that carries these fixed points. [Grinberg and Stanley](https://arxiv.org/abs/2307.05569)

**Proof.** In a fixed packing the used vertices are a union of whole blocks. Its successor commutes with rotation, so from any used block it maps equivariantly and bijectively onto a single block. The resulting permutation on used block indices decomposes into fixed indices and cycles. At a fixed index a nonzero allowed step on that circulant yields one internal Hamiltonian cycle. At an index with no crossing, the choice of an empty block or a signed such step has exactly \(p\) possibilities. Encode it as zero or the signed step in \(\mathbb F_p\). Exactly one member of each pair of opposite nonzero steps is allowed.

On a quotient cycle of length \(\ell\), every edge map upstairs is a translation in the chosen coordinates. Store its intercept at its initial block, giving \(\ell\) field entries. The sum of the intercepts is the translation after one return around the quotient cycle. Sum zero gives \(p\) short cycles, each of length \(\ell\), permuted transitively by \(g\). A nonzero sum gives one cycle of length \(p\ell\). Both cases are eligible exactly when \(\ell\) is odd, and both admit two invariant colorings. For short cycles invariance forces a common color. The quotient remembers that sign. This description is invertible from the quotient colored packing and one field entry at every block. Reversing the sign of a block generator in its coordinate system only changes the encoding.

**The same bijection for every finite group of odd order.** Take any such group \(G\) of order \(N\), let each block be a Cayley tournament on \(G\) for its left regular action, and let the same group act diagonally. Then
\[
                  \mathcal C_2(L)^G\ \cong\ \mathcal C_2(Q)\times G^m.
\]
An equivariant map from one regular copy of \(G\) to another is right multiplication by a single group element. Around a quotient cycle of length \(\ell\), the product of these edge elements is some \(t\in G\). Upstairs there are \(N/\operatorname{ord}(t)\) cycles of length \(\ell\operatorname{ord}(t)\), permuted transitively by left translation on the cosets of \(\langle t\rangle\). Since \(N\) is odd, precisely the odd quotient cycles are admissible. At a noncrossed block either nothing is selected or all right-step cycles for an allowed element \(d\ne1\) are selected. The group acts transitively on these cycles as well. Send the common positive sign to \(d\), the negative sign to \(d^{-1}\) and the unused block to the identity. The tournament property gives exactly one allowed step per inverse pair. These local coordinates and the signs on quotient cycles reconstruct the fixed colored packing even when \(G\) is nonabelian.

If colors are omitted and \(z\) instead marks the number of actual cycles upstairs, the same proof gives the exact fixed-packing polynomial
\[
 \sum_{\substack{\mathcal A\text{ packing in }L\\g\mathcal A=\mathcal A}}
 z^{|\mathcal A|}w^{|V(\mathcal A)|}
 =
 \sum_{D\text{ packing in }Q}
 \prod_{i\notin V(D)}\left(1+\frac{p-1}{2}zw^p\right)
 \prod_{C\in D}p^{|C|-1}w^{p|C|}
             \big(z^p+(p-1)z\big).
\]
Here \(|C|\) denotes its length. At \((z,w)=(2,1)\) this *uncolored* fixed sum with all colorings weighted equals \(p^mP_Q(2+(2^p-2)/p,1)\). The fixed **colored** sum instead equals \(p^m H(Q)\) because the short cycles must have the same sign. This distinguishes two integer operations on the same histories.

**The full polynomial can be decoded.** For the arbitrary odd group, define the order enumerator
\[
 B(z)=\sum_{t\in G}z^{N/\operatorname{ord}(t)},\qquad
 A(z,w)=1+\tfrac12w^N\big(B(z)-z^N\big).
\]
The ordinary uncolored fixed-packing polynomial above generalizes to the single expression
\[
          F^G_L(z,w)=A(z,w)^m
              P_Q\!\left(\frac{B(z)}{N},\frac{Nw^N}{A(z,w)}\right).
\]
Indeed the internal step options use exactly one element of each nonidentity inverse pair, giving \(A\). On a quotient cycle with \(\ell\) blocks, any prescribed return product has exactly \(N^{\ell-1}\) factorizations into \(\ell\) ordered group elements. Its term is \(N^{\ell-1}w^{N\ell}B(z)\), proving the formula. **For known \(m,G\), this transformation is injective on bivariate polynomials over \(\mathbb Q\).** The first argument is nonconstant in \(z\) because the identity supplies \(z^N\). Over \(\mathbb Q(z)\) the second argument is a nonconstant Möbius function of the transcendental \(w^N\), so powers of the second argument remain linearly independent. Thus the fixed enumerator recovers the full two-variable quotient packing polynomial. Among group data it only requires the numbers of elements of each order.

**Topological fixed-point consequence.** Let \(K(T)\) be the simplicial complex whose vertices are directed odd cycles and whose faces are disjoint packings. In its geometric realization, a point fixed by \(g\) has constant barycentric coordinate on each used cycle orbit. Each orbit consisting of mutually disjoint cycles therefore produces one fixed vertex at its barycenter, and sets of such vertices span fixed simplices precisely when their unions are disjoint. For a transitive quotient on three blocks the fixed space is the join of three sets of \((p-1)/2\) points. For a directed triangle quotient it is that same join together with **\(p^3\) isolated points**. Each of the \(p^3\) intercept choices gives a single orbit of cycles covering all three blocks, so it neither contains nor extends another fixed face. Thus the Euler characteristic of the fixed space increases by exactly \(p^3\). This is also the change of the Lefschetz number: on simplicial chains the trace receives contributions only from setwise fixed faces, with orientation sign positive since every cycle orbit of an odd-order permutation has odd cardinality. Equivalently use barycentric subdivision, where a setwise fixed simplex is pointwise fixed.

For the Paley blocks of width 11, there are 1,331 isolated points in addition to the common join of three five-point sets. At width 23 the corresponding numbers are 12,167 and eleven-point sets. The finite-field projectors select codewords in the prior knot calculation; the rotation here acts on disjoint cycle supports and their sign choices. [Paley knot-to-code construction](../frozen_flow_torus_knots_prime_codes_20261130/README.md)

## The first term that sees the quotient

Replace each vertex \(i\) of a tournament \(Q\) by a tournament \(B_i\) on \(\mathbb Z/p\) preserved by translations, where \(p\) is any odd prime. Orient every edge between two blocks according to \(Q\). Write \(L\) for the resulting tournament and \(P_i=P_{B_i}(z,w)\). Coefficientwise in \(\mathbb Z[z,w]\),
\[
 P_L\equiv \prod_i P_i+
 p^2w^{3p}(z^p-z)
 \sum_{\substack{C\subseteq V(Q)\\Q[C]\text{ a directed triangle}}}
 \prod_{i\notin C}P_i
 \pmod {p^3}.
\]
In particular, one transitive quotient triangle and one cyclic quotient triangle on the same three blocks give polynomials whose difference has coefficients all divisible by \(p^2\), with at least one coefficient of valuation exactly two. Nevertheless all integer evaluations of their difference are divisible by \(p^3\). At widths 11 and 23 the two visible possibilities are eleven triangles or one 33-cycle, and twenty-three triangles or one 69-cycle, respectively. One can use the Paley tournaments for the constituent blocks.

**Proof.** A packing is a partial permutation of the vertices, its successor map. Independent rotations act on packings by conjugation and preserve both grades. Join two block indices whenever the packing traverses an arc between them. In any connected component of this graph containing an edge, all coordinate restrictions of its rotation stabilizer have the same kernel. Indeed, a stabilizing translation fixing the tail of a used arc fixes its successor. One fixing the head fixes its predecessor. A zero coordinate fixes that entire block, so this propagates across the component. On \(r\) active blocks in one component the stabilizer consequently has dimension at most one and the orbit size is divisible by \(p^{r-1}\). Each such component contains at least three blocks, since a closed directed walk in a tournament that crosses blocks requires at least three. Components and untouched blocks can be rotated separately.

Modulo \(p^3\), the only possible contribution beyond the block product therefore uses exactly one component of three blocks and a one-dimensional stabilizer there. A closed walk on three active indices forces a directed quotient triangle. A stabilizer generator has nonzero coordinates \((a,b,c)\). Each of its three coordinates is transitive on its own block. One crossing from the first block to the second forces every first-block successor into the second. Repeating around the three-block component forces three equivariant bijections along the quotient triangle. In coordinates scaled to the generator, each bijection is translation by an intercept. For each stabilizing line there are \(p^3\) choices of the three intercepts. With intercept sum zero the return on the first block is the identity, producing \(p\) disjoint directed triangles in \(p^2\) cases. In the other \(p^2(p-1)\) cases the return is a nontrivial translation, giving one directed cycle of length \(3p\).

There are \((p-1)^2\) lines with three nonzero coordinates, as seen by normalizing the first entry to one. Every configuration just counted has a unique stabilizing line by the dimension bound. Their total contribution on that triangle is
\[
 w^{3p}p^2(p-1)^2\big(z^p+(p-1)z\big)
 \equiv w^{3p}p^2(z^p-z)\pmod{p^3}.
\]
The other blocks independently supply internal packings. The displayed coefficient of \(w^{3p}z^p\) establishes sharpness when the quotient itself is a triangle. Fermat's little theorem gives the stated vanishing on every integer evaluation. Thus retaining the polynomial detects a quotient triangle that every scalar over the prime field misses at this precision. Reversing one quotient arc here reverses an entire \(p\)-by-\(p\) rectangle of physical arcs.

## A physical edit must break each independent block

**PROVED.** More generally suppose a tournament admits independent rotations of finite regular groups of orders \(N_i>1\) supported on disjoint vertex sets \(B_i\). After reversing any collection of physical arcs, both endpoint heights are divisible by the product of the \(N_i\) over blocks containing none of the edited endpoints. Those groups still act on each orientation, and each acts freely in their direct product on ordered Hamiltonian paths. Thus reaching a coprime height pair from a tournament with \(m\) such blocks requires at least \(\lceil m/2\rceil\) edited arcs. With exactly two blocks and one edit, its endpoints must lie one in each. In particular a unit flip can start with at most two such disjoint blocks even if a large ambient symmetry helps select its quotient. This strengthens the [common stabilizer criterion](../chanpak_arc_fiber_grammar_20261122/SELF-CONVERSE.md) into an edit count for this family.

At exponent 61 the number \(E_{61}-1=(2^{60}-1)(2^{61}+1)\) has 11-adic valuation one, and neither \(E_{61}-1\) nor \(E_{61}+1\) is divisible by 23. For the 11-adic statement, \(2^{10}-1=1023=11\cdot93\) and \(1+2^{10}+\cdots+2^{50}\equiv6\pmod{11}\), while \(2^{61}+1\equiv3\pmod{11}\). At 23 use \(2^{11}\equiv1\) and \(E_{61}\equiv2^5(2^6-1)\equiv15\pmod{23}\). Consequently the lower endpoint can have at most one independently rotating block of width 11 and neither endpoint can contain any independently rotating block of width 23. The corresponding projectors can supply coordinates for an asymmetric construction. A surviving regular 23-action would rule it out.

## The order of a common rotation and the radical of an additive triple

**PROVED.** Allow odd block widths \(n_i\ge1\) with cyclic translations of the whole block. On a connected crossed component \(I\) the orbit size under its independent rotations is divisible by
\[
 \frac{\prod_{i\in I} n_i}{\gcd_{i\in I} n_i}.
\]
The same kernel argument gives an injection of the stabilizer on these coordinates into each cyclic coordinate group. In particular it is cyclic and its order divides the displayed gcd. This is the exact arithmetic distinction between a common rotation and separate rotations.

For positive pairwise coprime odd widths \(A,B,C\), compare the cyclic and transitive three-block quotients. The **content** (gcd of the integer coefficients) of their bivariate packing polynomial difference is exactly \(ABC\). Every crossed packing of the cyclic quotient uses all three blocks, and the rotation stabilizer is trivial there. The coefficient of \(w^3z\) is exactly \(ABC\), from choosing one vertex in each block. All internal packings cancel. This also covers widths one.

For a primitive additive triple \(a+b=c\), take its three odd parts as widths, retaining multiplicities in their integers. Then this content is \(M=abc/2^{v_2(abc)}\), and \(2\operatorname{rad}(M)=\operatorname{rad}(abc)\). This recovers the prime-support and repeated-power coordinates of the [abc radical-defect study](../abc_euler_product_phases_and_radical_defect_20261127/README.md) from a polynomial on tournaments. The map forgets both the omitted power of two and the addition law. In particular the odd widths of \((h,2,h+2)\) with \(h\) odd give content \(h(h+2)\) for every positive odd \(h\), including the forbidden tournament heights. At \(h=E_{61}-1\) the exact content is \(E_{61}^2-1\). These integers index block sizes in this construction.

**CONDITIONAL, equivalence over this family.** The integer abc conjecture for positive primitive triples says equivalently that for each \(\epsilon>0\) there is \(K_\epsilon\) such that \(c\le K_\epsilon(2\operatorname{rad}(M))^{1+\epsilon}\) for every preceding additive input triple. The content formula is unconditional. Recovering an absolute Hamiltonian height or a one-physical-arc crossing would require an additional construction. [Ellenberg's formulation of abc](https://arxiv.org/abs/math/9909098)

**FINITE-EXACT.** Run `python3 -B ARITHMETIC.py` in this directory. The program counts odd cycles on each vertex subset, then partitions subsets into cycles. It checks the bivariate congruence at \(p=3\) on each of the four quotient isomorphism classes of order four, the sharp coefficient at order nine, two unequal-width contents, and the diagonal fixed-colored counts by an independent literal enumeration of cycle orbits.
