# The high bit on a wedge: 64 tilings, the aliquot twenty clock, and pseudo-doubling

**PROVED:** the RH high bit can be read by two selected order-five edge reports, even on unpaired phase populations, without reconstructing the phase or its invisible alternating mode. The raw-bit criterion remains equivalent to RH on substantially sparser quadratic and Pythagorean meshes. The 8×8 scans give an exact integer-versus-parity seam on those same six wedge positions. These are discrete comparison tests, not a proof that the RH bit always passes or a global arithmetic shtuka.

Sources: [the moving-modulus RH criterion](rh_discrete_residue_bit_overlap_20261209.md), [the signed eighth wedge](eighth_wedge_xor_octonion_schoenfeld_20261206/README.md), [paired boards](paired_tilings_multiplication_wedge_20261209/README.md), [the aliquot clock](aliquot20_base9_tournament_phase_decoder_20261209/README.md), [the 64→20 and ten-node distinction](radix9_64_two_twenty_reports_aliquot_metagraph_20261209.md), [phase tomography](aliquot20_phase_tomography_20261209/README.md), [integer 39 line scans](chess_39_dihedral_knight_integer_20261207/README.md), [the 39-sidecar](binary_39_alternating_63_golden_triples_20261206/README.md), [marked 39 flag](fifteen_flag_39_and_joint_marks_20261204/README.md), [the old pseudo-doubling computation](../../04-computation/pseudo_doubling_s141.py), and [the archived \(\sqrt2\) Pell split](sqrt2_splitting_recursion_integral_cyclotomic_defect_20261209.md).

## 1. Two folds of the 8×8 board really are different

Index the 8×8 board by \(0,\ldots,7\) on each axis, reflect either index by \(i\mapsto7-i\), then optionally exchange the axes. The two independent reflections fold the board to a 4×4 quarter: twelve strict-triangle positions (two masks) and four seam positions. This is exactly a quarter as a region; it is also a complete encoding of a reflection-invariant 8×8 board, not of an arbitrary 8×8 board. A marked 4×4 arbitrary binary board has \(2^{16}\) states. Each strict triangle, not the whole quarter, has six bits, hence 64 states. Label the strict upper positions by the six free comparisons \(13,14,15,24,25,35\) of the fixed five-vertex Hamilton spine. Folding by exchange as well gives six strict wedge orbits of size eight, and four diagonal-wall orbits of size four. The weighted eighth has \(6+4/2=8\) cells. Specifying a wall mask and any one order-five tiling gives one of the 64 \(\mathrm D_4\)-invariant boards on that wall fiber.

The 64 **cells** of an 8×8 address grid can also index the 64 tilings by \(w=8r+c\). But indexing is not the binary board above: in one use a phase is a cell address, in the other a whole mask. The 10 geometric orbit types of the cells have sizes \(8^6,4^4\); the 10 merged tournament node types count different objects, with sizes \(1,1,2,3,5,9,9,10,11,13\). A raw cell wedge cannot be the merged tournament quotient under any relabeling because those fiber sizes disagree. Even the 20 complement/reflection line reports and the 10 node reports are not nested *as reports about the starting tiling*: the line report is an unordered pair of endpoint nodes, not a chosen endpoint.

### A new 39 check: what the line reader sees after each fold

A difference board with vanishing row, column, and both full diagonal families is a polynomial
\[
 P(x,y)=(x-1)(y-1)(x-y)(xy-1)Q(x,y),\qquad \deg_x Q,\deg_y Q\le4.
\]
Indeed the four specializations are zero, so the four distinct irreducible factors divide; the degree bound is exact. This recovers the old dimension \(64-25=39\) over any field. Reversing one board axis makes the four-factor polynomial anti-reciprocal of degree three in that variable; exchange also negates it. On a reflection-invariant board, the kernel is therefore an anti-reversal-by-anti-reversal 5×5 coefficient array for \(Q\), and on a fully invariant board it must also be skew under exchange. Over a field of characteristic not 2, the anti-reversal space on 5 positions has dimension two. Hence the kernel dimensions on the two folds are \(2^2=4\) and \(\binom22=1\). In characteristic two the two signs disappear, giving reversal dimension three and symmetric exchange, hence \(3^2=9\) and \(3\cdot4/2=6\). All counts refer to the restriction of the same full line reader:
\[
\begin{array}{c|r|r|r}
\text{board space}&\dim&\text{line rank, char.}\ne2&\text{line rank, char. }2\\\hline
\text{unrestricted}&64&39&39\\
\text{two reflections}&16&12&7\\
\text{full square symmetries}&10&9&4 .
\end{array}
\]

In characteristic two the invariant-board reader sees **exactly the four wall bits**. Row and column sums cancel in reflected pairs. Along \(r-c=d\), the involution \((r,c)\mapsto(7-c,7-r)\) pairs all cells except the intersection with \(r+c=7\), when this intersection is an integer cell. These singletons read each wall orbit. The same cancellation applies to the other family. Thus the six-bit tiling is precisely the missing subspace of the parity line read at fixed seam.

Over integer counts the answer reverses: full line sums determine every binary invariant board, even if the seam is free. The one-dimensional rational kernel is generated by taking
\[
 Q=(x^4-1)(y^3-y)-(x^3-x)(y^4-1).
\]
In \(P\) the cell \((0,2)\) has coefficient 1 and the cell \((1,1)\) coefficient \(-2\). Any nonzero integer difference in the kernel is an integer multiple of this primitive matrix and exceeds 1 in absolute value somewhere, so it cannot be a difference of binary boards. With fixed walls the restriction is injective already on rational arrays, since the kernel generator is nonzero at \((1,1)\). This is an exact case where replacing an integral mark by its parity loses all of the six independent strict wedge coordinates.

The older **\(39=8\cdot1+4\cdot3+2\cdot5+9\)** is another object: a marked flag or the fixed-\(C_2\) signed kernel ledger. The tomography of two *consecutive* edge reports has rank 39 again, on phase masses rather than board cells. In Section 2 that particular rank-39 observation is shown not to detect the requested functional, while a rank-38 pair does. None of the three recoveries can be inferred from the common number.

## 2. Do not decode the entire aliquot clock when all that is wanted is its high bit

On the normalized aliquot chart, for a prime \(p=1+8r\), \(p\nmid20\), the actual output is \(s(20p)/16=4+11r\). The residue transport induced by the multiplier 9 on the input addresses is \(F(w)=9w-21\bmod64\). This is a residue transport, not a claim that multiplying a prime by 9 yields a prime. Write \(R\) for the reflection swapping bit positions \(1\leftrightarrow6,2\leftrightarrow5\), with 1 the least significant bit. Let \(Q(w)=\min\{w,63-w,Rw,63-Rw\}\) label the twenty line reports. (When using the geometric edge of the merged metagraph rather than the numerical code, retain the unordered endpoint-type pair as in the old enumeration.) Define the four selected line labels
\[
                       S=\{5,7,9,21\}.
\]
Then there is an **exclusive** sum rule valid for every phase:
\[
 [w\ge32]=[Q(F^4w)\in S]+[Q(F^{-4}w)\in S].
\]
No subtraction or decoding of other phases is necessary. To check it, \(F^{\pm4}(w)=33w\mp4\bmod64\), with \(33w=w+32[w\ {\rm odd}]\). The four selected fibers are
\[
 \{5,27,36,58\},\ \{7,11,52,56\},\
 \{9,23,40,54\},\ \{21,25,38,42\}.
\]
Their preimage under \(F^4\) is \([40,47]\cup[56,63]\); under \(F^{-4}\) it is \([32,39]\cup[48,55]\). They partition exactly the desired half. This also directly works for arbitrary signed populations: the upper-half mass is the sum of eight histogram bins at two times. The histogram comparison does not need to pair an individual trajectory across the views, because this particular functional is an additive sum of endpoint functions.

Here is an exact classification of how selective this is at size five. Allow any fixed times \(s<t\) from 0 to 63, and ask whether the two **marginal** edge histograms determine the upper-half mass of every distribution. The complete list is
\[
 (4,28),(4,60),(8,56),(16,48),(24,40),(28,36),(36,60).
\]
No single time suffices. For two times, make the bipartite multigraph with edge \(w\) from \(Q(F^s w)\) to \(Q(F^t w)\), weighted by \([w\ge32]\). The criterion is existence of potentials \(u(a)+v(b)=[w\ge32]\) on every edge; equivalently all alternating circuit sums of these specified weights vanish. Necessity follows by adding a small alternating circulation to a positive population; sufficiency is the sum of potentials against the histograms. The list is an exact finite enumeration with a short replay: loop over the 2,016 ordered-in-increasing-time pairs, construct the 64 edges, seed potential 0 at one vertex of each component and propagate \(p(\text{neighbor})=[w\ge32]-p(\text{vertex})\), reject on any discrepancy. For one time just reject when a bin contains both high and low values of \(w\). The chosen pair \((4,60)\) gives two connected components, each with twenty vertices, hence rank 38 on the forty measurements. The consecutive pair \((0,1)\), despite rank 39, fails. The useful datum is a specified functional in the span, not a count of all available dimensions.

The parity relay that recovers the remaining alternating population mode is unnecessary for this functional. \(F^{32}w=w+32\bmod64\); it fixes the time's alternating sign but complements the high bit. Consequently the high-bit functional pairs to zero against that invisible alternating mode. At every larger dyadic depth the same reasoning applies to the high bit of that depth: translation by half the modulus preserves the alternating mode whenever the depth is at least two. The specific four-bin rule above is for the order-five chart, not a claim about every larger native tournament clock.

### The exact RH implementation at arbitrary modulus

Let \(M\) be the least power of four at least \(2^{20}n^{3/2}\), and let \(d\in[0,M)\) be the integer area-difference residue defined in the preceding RH note. Put \(L=M/64\), \(w=\lfloor d/L\rfloor\). Then the one RH bit equals the two-bin-test sum above on this **high six-bit word**. This extends without reading the low remainder \(s=d\bmod L\). If one wants actual transport on all \(M\) residues, fix the tail \(s\) and use \(s+L F((d-s)/L)\) mod \(M\). It is an affine bijection on that fiber, not the unmodified action \(9d-21\) on the full residue. The statement uses the exact marked orientation of the clock and does not assume an arithmetic map sends the original prime-counting discrepancies at different \(n\) into that same orbit.

## 3. Pseudo-doubling gives genuine sparser raw-bit tests, but not an exponential sampling theorem

The underlying integer matrix \(H=\begin{pmatrix}1&1\\1&-1\end{pmatrix}\) satisfies \(H^2=2\,1\), \(H^\top H=2\,1\) and its image is the equal-parity lattice. So one half-step has length multiplier \(\sqrt2\); the square comparison doubles. In the threshold \(2^{20}X^{3/2}\), a half-step instead multiplies the target by \(2^{3/4}\). On real arguments the exact modulus exponent therefore advances by **three** after **eight** \(\sqrt2\)-steps (multiply \(X\) by 16 and the threshold by \(4^3\)), with the 3 carries determined by the starting fractional phase. This is a real scale calculation, not a claim about unmarked integer rounding or an exponential sample theorem.

There is a useful sparse theorem on actual *integer* comparison points. Let \(n_j\) be any increasing integer mesh tending to infinity with \(n_{j+1}-n_j=O(\sqrt{n_j}\log n_j)\). Then **RH is equivalent to the raw high bit vanishing at all sufficiently large \(n_j\)**, or to the equivalent pair of edge tests above both rejecting there. Unlike the quartic-mesh guard, this uses the raw highest binary digit, not a short-band NOR. For the unconditional unwrapping apply the prime number theorem to \(F(X)=V(X)-U(X)\): away from knots \(F'(X)=\operatorname{Li}_2(X)-\pi(X)=o(X/\log X)\). The gaps give \(|D(n_{j+1})-D(n_j)|=o(n_j^{3/2})\), including the \(O(1)\) rounding. Moduli at adjacent sites are equal or differ by a factor 4 eventually, since \(n_{j+1}/n_j\to1\). The same-sheet and modulus-switch proof therefore applies with the same \(M/8\) bound. If the bit test passes, the true integral sign holds with the rounding buffer at the sampled sites. Between them \(F\) changes by \(o(X^{3/2})\); hence \(U-V\le O(X^{3/2})\) everywhere. The off-line step of [Johnston's integrated sign theorem](https://arxiv.org/html/2201.06184#S3) contradicts this bound (higher powers change the integrated expression by \(O(X^{3/2})\)). The forward direction is the existing RH bound \(0\le V-U=O(X^{3/2}/\log X)\) eventually. The prime number theorem is not needed for a new arithmetic sign claim; here it is a *gluing guard* on the permitted gaps.

This applies separately on the integer-square rail \(j^2\) and its length-\(\sqrt2\) square rail \(2j^2=(\sqrt2\,j)^2\). It also applies separately on \(2j(j+1)\), \(2j(j+1)+1\), or \((2j+1)^2\), respectively the even leg, hypotenuse, and square of the odd leg of the adjacent-parameter primitive triples. Each mesh has \(O(\sqrt X)\) sites through \(X\). One may use a mesh growing like \(j^2(\log j)^2\), with \(O(\sqrt X/\log X)\) sites, still with the raw bit. None of this licenses testing just one geometric \(\sqrt2\) or power-of-four progression, whose additive gaps are macroscopic.

The transfer toward the arithmetic definition is now an explicit diagram: arithmetic and smooth charts give a shared signed moment, the overlap certifies that the modular representative is not on a shifted sheet, and the two selected line observations read only the sign functional. The 39 tests show concretely why to choose an observable for its behavior under the gluing, not its dimension. The outstanding arithmetic step is to predict the two selected edge exclusions without already computing the prime discrepancy.
