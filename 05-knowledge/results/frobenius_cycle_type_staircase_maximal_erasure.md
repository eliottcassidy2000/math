# The maximum staircase erasure compatible with a given Frobenius frame

This optimizes the [shared-frame normalizer test](https://github.com/eliottcassidy2000/math/blob/27f4ac88d01471579e62f4b4ccf762d3fbd71812/05-knowledge/results/strict_staircase_erasure_gauge_normalizer_20261212.md) over all initial names of the ports. The frame permutation is fixed up to conjugacy; after a naming is chosen, the staircase and indexed erasure quotient use that same common frame. If b_d is the number of cycles of length d of the permutation F, the maximum number of interior diagonal slots that can be erased while F still acts on the exact quotient is

    sum_d d · max(0,b_d−2).

In particular a transitive clock, or any permutation whose cycle lengths occur at most twice each, cannot tolerate even one erasure. The minimum number of interior diagonal positions one must retain, even with the best possible staircase order, is max(0,m−2) minus this sum, where m is the total number of ports.

Proof. Every erased slot i forces F to translate its ordered triple (i−1,i,i+1) into another erased triple. Therefore F permutes the connected overlap components of these triples by orientation-preserving translations. Each component is a consecutive interval, of width w≥3, with at most w−2 erased centers. If it has an orbit of d components, F^d translates that interval to itself, hence fixes it pointwise. Consequently the orbit consumes exactly w distinct F-cycles of length d (one for each relative position) and contributes at most d(w−2) erased centers. Summing over component orbits of size d yields the bound d(b_d−2) if there is any such orbit and zero if b_d<3. The same estimate applies even when components contain internal, unerased gaps.

For attainment, for every d with b_d≥3 make d consecutive blocks of width b_d. Each block contains the same relative indexing of the b_d cycles, at one successive phase of all of them. Between the blocks F is a pure translation and cycles the d blocks. Erase exactly the b_d−2 interior positions of each block. Adjacent blocks' marked triples never overlap: the last center of one and the first center of the next are three indices apart. Name the unused b_d<3 ports arbitrarily outside those blocks. This realizes the upper bound and exhausts the optimization.

This invariance is about an actual permutation acting on the partition into erased staircase measurements. It grants no freedom to erase its orbit marks in the Smith continuation problem and no global Frobenius action across different places.
