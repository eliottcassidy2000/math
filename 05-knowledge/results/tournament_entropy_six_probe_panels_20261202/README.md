# Six-site entropy probes: one adaptive bit, two fixed height probes, six fixed topology probes

The [first decoder](../tournament_entropy_triple_decoder_20261202/README.md) found 120 ambiguous height tables at order six, always 27 versus 33. A *probe* here means the input-versus-output entropy of an induced labelled triple; it is 2 or 3 bits, recording precisely whether the triple is cyclic. The baseline consists of the 31 labelled complete-site cut entropies. The present result separates the power of an adaptive probe from the cost of installing fixed probes, and distinguishes scalar height from the observable needed in a recursive construction.

## 1. What a single adaptive choice can recover

The replay exhausts all \(2^{15}\) labelled tournaments on six vertices. Of the 14,542 different baseline tables:
* 120 have two possible Hamiltonian counts; the same 120 have two possible full ordered path-cover profiles. The other tables already determine the full profile.
* 1,080 have two possible labelled cyclic-triple patterns. Every other table has only one, and no table has more than two.

Thus one adaptive probe suffices for the **entire labelled cyclic-triple pattern**, not just for the height. Given the table, retain its at most two candidates and query any triangle on which they disagree. This yields the full path-cover profile either by the finite decoder or by the [cyclic-triple / interval-inversion theorem](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf) combined with reversing each visit inside the inverted module. At order six the profile polynomial is \(x^6+2c_3x^4+(H-1-2c_3)x^2\), so the count and triangle number together distinguish exactly the relevant profiles.

Moreover, in each of the 120 count-ambiguous tables there are exactly **ten** winning triples. The replay identifies all possible sets of winning triples:
\[
          \mathcal W_D=\{C:\ |C|=3,\ |C\cap D|\ge2\},
          \qquad D\subset[6],\quad |D|=3 .
\]
There are twenty such sets. Once the table fixes \(D\), any triple in \(\mathcal W_D\) is a deterministic one-bit decoder. No single triple fixed in advance can work: it misses the majority family centered on its complement. Every pair of complementary triples hits all twenty families. No overlapping pair works: choose \(D\) with at most one vertex in each (use the outside of their union when the intersection has size at least two, or take one vertex from each exclusive side and the one outside if the intersection has size one). Thus exactly **two fixed probes**, with exactly ten optimal choices, recover the height and the complete ordered-cover profile.

This is useful beyond a standalone six-site tournament: if these sites form a homogeneous block, the two fixed probes, or one adaptive probe, recover every entry needed to substitute the block into **any** tournament exterior. The [returning-visit formula](../tournament_holography_exact_reentry_20261202/README.md) multiplies the appropriate ordered-cover counts along quotient words; internal orientation need not be recovered. As a restricted-access lower bound, take \(m\) such blocks in ordered join, each carrying the same local ambiguous table but independent height 27 or 33. Readers who see those block tables and the union-of-block tables must query each block at least once to determine the product. A triangle spanning different blocks is always transitive and supplies no additional information. This does not claim the complete table of all mixed cuts in the big tournament is blind.

## 2. The optimal six-probe panel for the labelled topology

To recover all twenty labelled cyclic-triple bits without adapting the choice, a fixed panel must hit the symmetric difference of the two candidate patterns for each ambiguous table. The replay forms the **95 distinct difference masks** and checks all \(2^{20}\) possible panels. The minimum is **six probes**, with exactly **30** optimal panels. All are described by the following small grammar, and every such panel is optimal:

1. Partition the six labels into three unordered pairs (15 choices).
2. Orient a directed triangle on the three pairs (two choices).
3. For each arrow \(P_i\to P_j\), probe \(P_i\cup\{v\}\) for both vertices \(v\in P_j\).

The proof of completeness and minimality at six is computational; the description of the resulting objects is exact. It has the same triangle-with-two-sites-per-block template as the prior reentry probe, but the measurement and the optimization are different.

## 3. Why 36 is a useful coordinate size, not just a match

Each minimal topology panel has a **\(6\times6\)** incidence matrix \(B\): six probe rows and six site columns, hence 36 slots and exactly 18 ones. If \(M\) is the adjacency of the perfect matching of the three pairs, then
\[
                    B^\top B=2I+\mathbf1\mathbf1^\top+M .
\]
A matched pair occurs in two common tests; an unmatched pair occurs in one; each site occurs in three. The eigenvalues are \(9,3,3,1,1,1\) by splitting the space into constants, the pair-constant zero-sum subspace, and the pair contrasts. Thus \(|\det B|=9\). Over \(\mathbb F_2\) this is invertible; its Gram matrix \(J+M\) is its own inverse. Modulo 3 the kernel is exactly the constants: two probes coming from the same arrow force the two successor coordinates to agree, and the three equations on the pair constants then give equality of all three. This is a flat linear routing check on vertex payloads. A cyclic-triple entropy bit is **not** the linear sum of three vertex labels, so this determinant does not replace the entropy census.

The grammar generalizes as a routing panel to \(m\ge3\) pairs in a directed cycle. In pair order its incidence is \(I_m\otimes J_2+P\otimes I_2\), with \(P\) the successor permutation. Pair contrasts are permuted; pair constants undergo \(a_i\mapsto 2a_i+a_{i+1}\). Hence
\[
                        |\det B_m|=2^m-(-1)^m .
\]
This gives 9 at three pairs, **33** at five pairs, and **63** at six pairs. The five-pair value is exactly the norm-one group order from the [31/33 field archive](../thirty_three_cyclotomic_archive_20261201/README.md), because it is the same plus-side integer \(2^5+1\), not because the arrays are isomorphic. An actual transfer across subjects comes from the [36-incidence and Collatz phase archive](../divisor36_collatz_cubic_lift_20261129/README.md): on \(\mathbb F_{37}^{\times}\), \(20=3/2\) has order 36, \(2=20^{13}\) and \(-1=20^{18}\). Thus the pair-constant recurrence closes nontrivially modulo 37 precisely when \(36\mid m\), since \(-2=20^{31}\) also has order 36. All these panels remain invertible modulo 2. This is a genuine phase-loss test for the recursive layout, not an optimal topology-decoding theorem above six vertices.

The earlier 36-incidence divisor problem had a reflection that forgot one antisymmetric distinction. Here the entropy table forgets at most one choice among two cyclic patterns; the fixed panel must still break every possible placement of that choice. That is why the adaptive and fixed budgets genuinely differ. The next exact question is whether larger quotient nodes admit short fixed panels selected by their module structure, rather than by searching all triples.
