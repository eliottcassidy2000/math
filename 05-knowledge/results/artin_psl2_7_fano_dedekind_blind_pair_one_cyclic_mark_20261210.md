# The Fano group has one hidden seventh-root Artin channel

The A5 golden pair suggests the corresponding seven-point test. For \(G=\operatorname{PSL}(2,7)\cong\operatorname{GL}(3,2)\), the automorphism group of the Fano plane, **five ordinary Dedekind charts and one marked cyclic Hecke chart recover all six signed Artin orders integrally**. Ordinary field probes alone miss exactly one dimension.

Use the irreducible basis \((1,3,\overline3,6,7,8)\). For a Galois extension with group \(G\), the intermediate field of \(H\) has Dedekind zeta corresponding to \(\operatorname{Ind}_H^G1\); from an order-seven cyclic subgroup use a one-dimensional nontrivial character \(\xi\) that occurs in \(3\). Artin formalism and cyclic Hecke theory then give the respective readings below. At any visible point the dot product of each row with the vector of Artin orders is the order read by that chart.

| Chart | Multiplicity row |
|---|---|
| \(G\), the base field | \((1,0,0,0,0,0)\) |
| \(S_4\), stabilizer of a Fano point | \((1,0,0,1,0,0)\) |
| \(7{:}3\), the order-seven normalizer | \((1,0,0,0,1,0)\) |
| \(D_8\), Sylow two subgroup | \((1,0,0,2,0,1)\) |
| \(C_4\) | \((1,1,1,2,1,2)\) |
| \(C_7,\xi\) (marked) | \((0,1,0,1,1,1)\) |

Subtract the base row, recover the \(6,7,8\) unit rows, isolate \(3+\overline3\) using \(C_4\), and subtract the known rational rows from the marked row to isolate \(3\). The matrix has determinant of absolute value one, so the decoder uses no finite-index division. Every permutation character is real, hence its multiplicities in \(3,\overline3\) coincide. This shows that a nontrivial mark is **necessary** for arbitrary signed divisor vectors and that these five ordinary rows already attain the maximum possible rank.

## Direct row checks and the seventh-root interpretation

Use [Evans–Pugh's character table, Table 3](https://orca.cardiff.ac.uk/id/eprint/58820/8/spectral_measures_G2-subgroups-v7.pdf#page=18), and the [GAP character-table library's descriptions of the maximal subgroups](https://docs.gap-system.org/v4.11.1/pkg/ctbllib/doc2/chap11_mj.html). In class order \((1,2,3,4,7a,7b)\), the element counts used for averaging the trivial subgroup character are
\[
 \begin{array}{c|rrrrrr}
 S_4&1&9&8&6&0&0\\
 7{:}3&1&0&14&0&3&3\\
 D_8&1&5&0&2&0&0\\
 C_4&1&1&0&2&0&0.
 \end{array}
\]
The \(S_4\) is the affine group of the four points complementary to a line, equivalently isomorphic to a point stabilizer. The 7-normalizer acts through the residue multipliers \(1,2,4\) on its cyclic subgroup, yielding the two triples of nonzero exponents. On \(C_7\), \(3\) restricts to exponents \(\{1,2,4\}\), \(\overline3\) to \(\{3,5,6\}\) (with a choice of generator); the degree \(6,7,8\) restrictions are respectively regular minus trivial, regular, and regular plus trivial. These give the marked row directly. The two triples are also precisely the forward and backward nonzero differences of the Paley tournament on seven labels. Thus the mark selects one orientation of that cyclic comparison, and the unmarked field probes see the sum of both.

The distinction from the real golden pair in A5 matters: \(3,\overline3\) here are complex conjugates, so their \(L\)-functions have conjugate divisors. At a **real** point their orders are equal and no orientation mark is needed to get the two individual orders (divide their sum by two). At a nonreal point the unmarked pointwise ambiguity is real and requires the mark for general recovery.

## Two ordinary rational channels have a direct positive Hecke reading

A fifth- or seventh-root mark need not always be used for a blind direction. In the Fano case take the sign character of \(S_4\), and a nontrivial character of the quotient \(C_3\) of \(7{:}3\). Direct weighted averages give
\[
  \operatorname{Ind}_{S_4}^G\mathrm{sgn}=7,\qquad
  \operatorname{Ind}_{7{:}3}^G\omega=8.
\]
For the first, the weighted class counts are \((1,-3,8,-6,0,0)\). For the second they are \((1,0,-7,0,3,3)\) because the two nontrivial quotient values add to \(-1\). Both detecting \(L\)-functions are nontrivial degree-one Hecke functions over their intermediate fields before induction; their Artin orders are nonnegative. The unimodular system recovers the other orders, but the signed differences needed to recover them do not imply their holomorphy.

Related: the [signed Gaussian divisor charts](artin_dedekind_gaussian_signed_divisor_charts_finite_failure_20261210.md) read actual orders even if a chosen factorization cancels, and the [weak signed enclosure rule](artin_gaussian_signed_divisor_weak_enclosures_cancellation_20261210.md) separates which local probes remain numerically certifiable under close pole-zero cancellation.
