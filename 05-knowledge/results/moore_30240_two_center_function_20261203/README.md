# Moore reconstruction from deficient centers and erased rows

**PROVED.** A candidate degree-57 Moore graph has two distinct exact reconstruction results. On a board with the specified two-center deficit profile, there are at most two labelled completions. In the edge-grid function on 56 symbols, the entire dictionary is determined by any 48 principal rows up to permuting the eight missing row names. Neither result assumes a particular automorphism group. The existence of a valid 56-symbol dictionary is **OPEN**.

| Input | What it determines | Boundary |
|---|---|---|
| Two named centers of positive deficiency, their deficits summing to the number of unit-deficient leaves | The exceptional leaf edge if needed, then the two center neighborhoods up to swap | At degree 57 the first possible twofold ambiguity is 112 missing edges |
| Principal Moore dictionary on 49 of 56 rows, retaining all column labels | All 364 missing unordered permutation slots, up to the seven row names | Direct polynomial-time recovery |
| Principal dictionary on 48 rows | All 412 missing slots, up to the eight row names | A false neighborhood forces an embedded projective plane of order seven. A pair-counting contradiction eliminates a second partition in each column |
| Order and labelled cyclic triples after arbitrary site erasures in the unshifted Moore tournament | The underlying graph up to naming the erased sites | Works through 102 erased sites, improving the prior guarantee of 99 |

The first proof uses survivors of full degree as witnesses. The second uses surviving grid cells with a common missing output as witnesses. At eight rows the witnesses can simulate a single missing point surprisingly well: in Hoffman–Singleton the analogous false cliques actually occur and are the Fano-plane configurations. At degree 57, a competing partition in even one column would require 384 pairs of hidden sites to share surviving neighbors when at most 196 pairs can do so. Independently, ambiguity in every column would force an eight-symbol subdictionary and an impossible degree-nine Moore graph. No finite assumption about degree 57 enters that argument. [Two-center proof and exact census](COMPLETIONS.md) · [Erased-row proof, equality case and decoder](ROW-ERASURES.md)

## The different roles of 30,240

The factorization $30,240=2^5 3^3\cdot5\cdot7$ gives divisor sum $120,960$, and the decimal digit sum is nine. Its graph role comes from two relabelling actions with stabilizers of order 120. There are 30,240 Petersen adjacency matrices on ten fixed sites and 30,240 oriented perfect matchings on the same sites. A connected incidence relation has twelve partners per object and $9!$ incidences. For the two-center profile the Petersen orbit gives an exact count of **75,524,400 distinct completable partial boards with their unordered marked center pair**. [Arithmetic occurrences, incidence and matching bounds](ARITHMETIC.md) · [Completion census](COMPLETIONS.md)

The same Petersen matrices split canonically into **5,040 sets of six**. The XORs of a sextet form a binary code with enumerator $1+6z^{15}+15z^{24}+10z^{27}$. Thus one construction gives 31 nonzero graphs and ten graphs with 27 edges; the latter recover $K_{3,3}$ through the complement of its line graph with an added universal vertex. Sixteen codewords have all degrees even and sixteen have all degrees odd. In a fixed reference order, reversing the edges of each of the six Petersen graphs gives six tournaments with pairwise disjoint Hamiltonian path sets. Every nonconstant quotient of the 30,240 boards equivariant for all ten-site relabellings has a multiple of five classes. A 56-class quotient therefore requires a change of symmetry assumptions. [Sextets, switches and quotient obstruction](PETERSEN_SEXTETS.md)

There is also a path consequence of the two-center theorem. The common undirected graph of two distinct completions has no spanning path. If the centers are adjacent, their common component is their single edge. If they are nonadjacent, their only common retained incidences in the intersection lead to the same vertex. A spanning path would need both centers as endpoints and use its two edges at that vertex, leaving no way to reach the other sites. Consequently any spanning path using only Moore edges distinguishes the two labelled completions, for any common choice of orientations. For the full tournaments obtained by orienting the missing graph edges too, the permitted steps change. [Moore-supported paths and full tournament fibres](../moore_class_paths_and_odd_spectra_20261203/README.md)

The geometric and arithmetic arguments meet on the integral eigenvectors of the hypothetical adjacency matrix. A false individual 48-cell footprint in some chart is equivalent to an embedded plane, to two 400-cocliques meeting in 343 sites, and to a $-8$ eigenvector of squared norm 114. No nonzero integral vector for that eigenvalue is shorter, squared norm 116 is impossible, and at 118 the missing pairs on either shore must form the same cycle type. Of 29,269 possible cycle types, 14,647 survive the determinant test. [Equivalence and arithmetic obstruction](ROW-ERASURES.md#which-integral-eigenvectors-produce-deceptive-neighborhoods)

## What a Jacobian tells us

The three-dimensional constant-Jacobian collision persists in dimension 56 by adjoining 53 identity coordinates. More strongly, for any specified finite derivative order, there are determinant-one polynomial lifts of the same symbol permutations with identical derivatives through that order on the whole symbol hyperplane, one collection invertible and the other globally noninjective. A different, **55-dimensional** Jacobian does detect Moore failures: interpolate the endpoints of all routes from a fixed marked symbol on the affine span of the 56 one-hot vectors. Its derivative corank exactly counts missing destination symbols. In the reciprocal translation rule modulo 56 the direct Latin test succeeds, yet this corank is 54. [Jacobian constructions and collision example](JACOBIAN.md) · [Gao, explicit three-dimensional counterexample](https://arxiv.org/html/2608.00222v2)

The distinction also matters for Chan–Pak. The sextets give disjoint sets of paths and the row inverse constrains which marked paths can encode the same graph. Prescribing the *number* of all Hamiltonian paths at a tournament node requires a further counting argument. The previous one-arc constructions give a common marked loss on particular primes and their septuples, and the 13-site two-edit witness has both successful and failing exponents on literal clock windows. A proof that every admissible prime and its septuple occur with a common loss remains open. [Prime and septuple constructions](../septuple_two_edit_growth_20261202/README.md) · [Marked class polynomial and Chan–Pak distinction](../moore_class_paths_and_odd_spectra_20261203/DEFECT.md)

## Reproduction

Run these commands here. The row replay covers one marked Hoffman–Singleton edge at all two- and three-row erasures, the two-center replay compares against the 30,240 labelled Petersen graphs, and the sextet replay enumerates their full sextet partition. The Jacobian checks require SymPy.

```sh
python3 -B row_erasure_check.py
python3 -B completion_check.py
python3 -B petersen_sextets_check.py
python3 -B arith_check.py
python3 -B jacobian_check.py
```
