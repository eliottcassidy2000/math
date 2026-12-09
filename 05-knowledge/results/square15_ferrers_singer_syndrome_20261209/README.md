# The 8-to-9 square-sum path carries a Ferrers prefix and a Fano repair

**New construction, 9 Dec 2026.** A single three-bit chart places the fifteen physical square-sum vertices in \(\mathbf P^3(\mathbb F_2)\). The first five affine phases are precisely the legal three-slot Zeckendorf masks. Six intervening vertices give their actual affine directions. The unused square-sum edge \(1\!-\!3\) supplies the seventh direction by a three-bit syndrome that selects one correction. The same marks read the 9/25 shell distinction by a single linear functional, and the return from 9 to 8 is a quadratic feedback move joining a seven-cycle to its fixed point.

Inputs: the [8/7 reflection sheets](../square15_endpoints_and_343_split_clock_20261209.md), the [physical chord and its large-order repair](../micro_macro_descent_atlas_20261205/SQUARE-15-34-ALTERNATING-REPAIR-AND-PLANAR-KELLER.md), the [Ferrers pyramid and four-vertex tournament cube](../tournament_cube_zeckendorf_ferrers_packing_20261209.md), the [marked eight-position Fano histories](../simplex_tournament_mod18_20261205/SIGNED-COLLATZ-70-EQUIFIBRES.md), and the [adaptive capture of only unresolved comparison coordinates](../aliquot20_phase_tomography_20261209/SELECTIVE-REPAIR.md). Standard geometric background: [Stanley's chain polytopes](https://math.mit.edu/~rstan/pubs/pubfiles/66.pdf) and [Singer's cyclic finite geometry](https://doi.org/10.1090/S0002-9947-1938-1501951-4). Here all field arithmetic is explicit.

## 1. Read the eight affine ports and seven directions together

Use the two inherited rows of the physical path
\[
 P=(8,15,6,13,4,11,2,9),\qquad M=(1,10,3,12,5,14,7).
\]
The chain visits \(P_i,M_i,P_{i+1}\). On \(\mathbb Z/16\) the formulas \(P_i=8+7i\) and \(M_i=1+9i\) modulo 16 give these rows, with the omitted virtual \(M_7=0\). The seam edges \(P_iM_i\) sum to 9 or 25, and \(M_iP_{i+1}\) always sums to 16. The sole other physical edge in \(Q_{15}\) is \(M_0M_2=1\!-\!3\).

Take \(K=\mathbb F_2[\alpha]/(\alpha^3+\alpha^2+1)\), so \(\alpha\) has order seven. Give \(P_i\) an affine mark \(x_i\) in the order
\[
 0,\ 1,\ \alpha,\ \alpha^2,\ \alpha^3,\ \alpha^4,\ \alpha^5,\ \alpha^6
 \quad\longleftrightarrow\quad 0,1,2,4,5,7,3,6
\]
in binary masks of the ordered basis \((1,\alpha,\alpha^2)\); the first bit is the least significant. With Fibonacci weights \(1,2,3\), the first five masks represent \(0,1,2,3,4\) in order, and they are **all** the legal masks (no adjacent ones). The last three are the carry cases. Starting from \(0\) then iterating multiplication by a primitive root in its ordered polynomial basis, the other cubic \(\alpha^3=\alpha+1\) would put the adjacent pair \(011\) into that fifth position. Thus the Ferrers prefix selects this feedback polynomial within the two cubic Singer charts.

The seven successive displacements \(x_i+x_{i+1}\) have masks
\[
 1,3,6,\underline{1},2,4,5.
\]
The only extra copy is in slot 3, where the missing direction is 7. Mark the \(M\) row by \(\eta=(1,3,6,7,2,4,5)\), changing that slot and no other. Now
\[
 P_i\mapsto(1,x_i),\qquad M_i\mapsto(0,\eta_i)
\]
is a bijection onto the fifteen nonzero vectors of \(\mathbb F_2^4\), the points of \(\mathbf P^3(\mathbb F_2)\) because the only nonzero scalar is one. Six triples \(P_i,M_i,P_{i+1}\) are actual projective lines. This is maximal: the sum of all seven nonzero directions is zero, but the sum of the seven true displacements is the nonzero endpoint displacement \(x_0+x_7\). Even an arbitrary permutation of the eight affine marks cannot make all seven triples lines while assigning distinct directions. Conditioned on the specified Ferrers prefix, an exact six-permutation replay finds this unique order attaining six.

## 2. The actual chord and the endpoint jointly supply the missing direction

The projective names of physical vertices \(1,3,12\) are \((0,1),(0,6),(0,7)\) in mask notation. Thus
\[
 \eta_3=\eta_0+\eta_2,\qquad
 \eta_2=x_0+x_7,\qquad
 \eta_3=(x_3+x_4)+(x_0+x_7).
\]
The unused square-sum edge \(1\!-\!3\) singles out the missing direction by completing a Fano line with 12. Independently the displacement from 8 to 9 equals the direction at physical vertex 3. These are the same one-slot repair. The augmented projective triple \(\{1,3,12\}\) is a line at infinity, **not** a claim that its three pairs are square-sum edges. No edge is added between 8 and 9.

There is a coding implementation: use the seven direction marks as the columns of the three-row binary syndrome matrix. This is the parity-check matrix of the \([7,4,3]\) Hamming code: all columns are nonzero and distinct (so no weight-one or two words in the kernel), and a Fano line gives weight three. The two unit marks at 1 and 3 have syndrome exactly the column at 12, so 12 is the unique one-bit completion. Likewise if the seam layer makes one transmission error, its syndrome locates the erroneous incidence. The three lines through the repaired point 12 pair off the other physical axis vertices as
\[
 \{1,3\},\qquad \{10,14\},\qquad \{5,7\}
\]
with pair sums \(4,24,12\). The first is the extra physical square chord; the second belongs to the distinct shell-reading line below. These pairs are computed by translating the six directions by 7, not inferred from the three sums.

## 3. The shell is a character, and the eight-cycle is a one-switch return

For \(\eta=a+b\alpha+c\alpha^2\) put \(\ell(\eta)=a+b\) over \(\mathbb F_2\). Then
\[
 P_i+M_i=17+8(-1)^{\ell(\eta_i)}.
\]
Thus the three 25 seams are the line \(\eta_1,\eta_3,\eta_5\), physical labels \(10,12,14\), and the four 9 seams are its complementary affine plane. The shell numbers come from a constant plus one character; the direction at the unique repair lies at the intersection of the chord line and the 25 line. Summing, the seam contributes 111 and the seven ordinary 16 edges contribute 112. The one-unit difference also follows from the endpoint direction without using the field chart: the path degree budget is \(2\sum_{j=1}^{15}j-(8+9)=223\). On the combinatorial reflection family \([1,2q-1]\) with even \(q\), endpoints \(q,q+1\), and ordinary sum \(2q\), the same difference is one, by \(2\sum j-(2q+1)=4q(q-1)-1\). These labels need not all be squares for general \(q\); the [known simultaneous-Pell rigidity](../square15_endpoints_and_343_split_clock_20261209.md) gives the square case at 15.

The order-seven multiplication \(L(x)=\alpha x\) fixes zero. Swap just the two **output** labels 0 and 1 after multiplication. The resulting permutation is the actual eight-phase succession in the affine row, including the marked wrap \(P_7\leadsto P_0\) without declaring a new physical edge. In bit coordinates it is
\[
 (a,b,c)\longmapsto \big(c+(1+a)(1+b+c),\,a,\,b+c\big).
\]
Indeed the linear step has output \((c,a,b+c)\), and only when the last two coordinates vanish does the swap flip the first. A quadratic bit is optimal for this cyclic task: an affine permutation of \(\mathbb F_2^3\) with order eight would embed in \(\mathrm{GL}_4(\mathbb F_2)\) with order eight; a matrix of 2-power order in dimension four is unipotent and its fourth power is already the identity. So a single conditioned bit genuinely advances from the linear Fano period seven to the affine period eight. In the [343-site transport](../square15_endpoints_and_343_split_clock_20261209.md) the order-seven factor is an additive clock, not this vector addition: the legitimate dictionary is \(t\mapsto\alpha^t\) on nonzero Fano directions and \(i\mapsto x_i\) on the eight-phase row.

The same bit order can be used in the prior tournament cube: take \(b\) as the long chord of the fixed four-vertex spine. Its Hamiltonian counts along the marked affine row are \(1,3,5,3,5,5,5,5\). All three illegal Ferrers masks share the same count 5, but are separated by the feedback clock. Along the physical high seams, the change of the count along the corresponding affine step sums to \(4\); along the low seams it sums to \(0\). This is obtained by applying the [actual cubic read](../tournament_cube_zeckendorf_ferrers_packing_20261209.md) to the eight addresses. It is not a count of Hamiltonian paths of the square-sum graph.

## 4. Extend the repair and pay for exactly the necessary changes

Let \(q=2^d,\ d\ge2\), take primitive \(\alpha\in\mathbb F_q\), and list \(0,1,\alpha,\ldots,\alpha^{q-2}\). On the \(q-1\) incidence slots, the first true direction is 1 and the others are \((1+\alpha)\alpha^{i-1}\) for \(1\le i\le q-2\). There is exactly one repeat of 1 and one missing direction \(h=1+\alpha^{-1}\). Put \(h\) at the repeated slot \(i_*\). In every dimension the predecessor of that slot has direction \(\alpha^{-1}\), because \((1+\alpha)\alpha^{i_*-1}=1\); this is true even when the repeat is the last slot. Thus a **single** paired read with the initial slot closes the repair:
\[
 \eta_{i_*}=\eta_0+\eta_{i_*-1}.
\]
In dimension three the actual extra chord is between slots 0 and 2, forcing \(i_*=3\) and \(\alpha^2(1+\alpha)=1\), the same polynomial chosen by Ferrers legality. This is a constructive coincidence of the two independent selectors. The all-order chart is projective; it supplies square-sum incidences only when the independent integer shell conditions hold.

There is also a constructive way to synchronize the repaired directions with high and low seams in any \(d\): take the alternating-index high slots \(i=1,3,\ldots,q-3\) from the reflection model, and any nonzero linear probe \(\ell\). There are exactly \(q/2-1\) high slots and the same number of nonzero kernel directions. Pair every high slot wrongly outside the kernel with a low slot wrongly inside, and swap their direction marks. This retains a permutation of all nonzero directions and achieves the desired shell reading. For the chosen \(\ell\), it changes exactly the wrongly labelled slots: this is optimal among repairs retaining that shell probe, and minimizing over \(\ell\) gives the optimal such linear reader. Retain a conditional transport mark only at those exchanged slots when the actual displacement is required.

The zero-extra-swap behavior is exceptional. For \(d\ge5\) the high slots contain a run of at least \(d\) consecutive powers of \(\alpha^2\), times an initial factor, even after excluding the single repaired slot: \(q/2-2>2(d-1)\). These \(d\) are a basis since \(\alpha^2\) generates \(\mathbb F_q^\times\), so the high slots cannot already lie in one hyperplane. For \(d=4\), avoiding four consecutive powers would require the only change exactly in the middle high slot, \(i_*=7\). For the two primitive quartics \(X^4+X+1,\ X^4+X^3+1\), the repeated slots are respectively 12 and 4. At \(d=2,3\) no additional swaps are needed in the displayed charts.

Quantitatively, for **every** primitive seed in large dimension the necessary number of swaps is \(q/4+O(\sqrt q\log q)\), uniformly over all nonzero probes. To see this, write \(H\) for the set of high indices and put \(S_\ell=\sum_{i\in H}(-1)^{\ell(\eta_i)}\). The exact number to swap is \((|H|-S_\ell)/2\). Apart from the one replacement (cost at most 2 in \(S_\ell\)), this is an incomplete additive-character sum on a consecutive range of powers of \(\alpha^2\). The Fourier coefficients of the complete sequence on \(\mathbb Z/(q-1)\) have magnitude \(\sqrt q\) at nonzero frequencies and magnitude 1 at zero. For a nontrivial multiplicative character, square the Gauss sum and set \(x=uy\); the sum over \(y\ne0\) is \(q-1\) at \(u=1\) and \(-1\) otherwise, yielding \(q\). The Fourier transform of an interval has normalized \(\ell^1\) norm \(O(\log q)\), by the geometric series bound in distance from zero frequency. This proves the estimate and so quantifies the conditional information cost without asking the higher chart to pretend it is the three-bit one. At \(d=3\) the true square shells, the finite-field syndrome and Ferrers legality happen to make this entire second correction unnecessary.

[Exact replay](replay.js): the six completions of the Ferrers prefix, the one-slot correction, all projective parity checks, the feedback cycle, and balanced least swap counts \(0,0,2,5,12,26,56\) for the specified primitive examples in dimensions \(2,\ldots,8\).
