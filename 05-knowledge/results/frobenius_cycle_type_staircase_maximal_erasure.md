# The maximum staircase erasure compatible with a given Frobenius frame

This optimizes the [shared-frame normalizer test](https://github.com/eliottcassidy2000/math/blob/27f4ac88d01471579e62f4b4ccf762d3fbd71812/05-knowledge/results/strict_staircase_erasure_gauge_normalizer_20261212.md) over all initial names of the ports. The frame permutation is fixed up to conjugacy; after a naming is chosen, the staircase and indexed erasure quotient use that same common frame. If b_d is the number of cycles of length d of the permutation F, the maximum number of interior diagonal slots that can be erased while F still acts on the exact quotient is

    sum_d d · max(0,b_d−2).

In particular a transitive clock, or any permutation whose cycle lengths occur at most twice each, cannot tolerate even one erasure. The minimum number of interior diagonal positions one must retain, even with the best possible staircase order, is max(0,m−2) minus this sum, where m is the total number of ports.

Proof. Every erased slot i forces F to translate its ordered triple (i−1,i,i+1) into another erased triple. Therefore F permutes the connected overlap components of these triples by orientation-preserving translations. Each component is a consecutive interval, of width w≥3, with at most w−2 erased centers. If it has an orbit of d components, F^d translates that interval to itself, hence fixes it pointwise. Consequently the orbit consumes exactly w distinct F-cycles of length d (one for each relative position) and contributes at most d(w−2) erased centers. Summing over component orbits of size d yields the bound d(b_d−2) if there is any such orbit and zero if b_d<3. The same estimate applies even when components contain internal, unerased gaps.

For attainment, for every d with b_d≥3 make d consecutive blocks of width b_d. Each block contains the same relative indexing of the b_d cycles, at one successive phase of all of them. Between the blocks F is a pure translation and cycles the d blocks. Erase exactly the b_d−2 interior positions of each block. Adjacent blocks' marked triples never overlap: the last center of one and the first center of the next are three indices apart. Name the unused b_d<3 ports arbitrarily outside those blocks. This realizes the upper bound and exhausts the optimization.

This invariance is about an actual permutation acting on the partition into erased staircase measurements. It grants no freedom to erase its orbit marks in the Smith continuation problem and no global Frobenius action across different places.


## Two regular sheets give a sharp simultaneous-test hierarchy

By [the whole-group extension](https://github.com/eliottcassidy2000/math/commit/344baf55645704938182a6dec63ce74eb526a25f), the sufficient orbit datum is now the isomorphism type of each transitive group action, not its cardinality alone. This gives a clean instance where completing the full list of generators is necessary. Let a finite group G act by left translation on **two marked regular copies** of itself. For a set of tested frame changes generating H≤G, its restriction is exactly 2[G:H] copies of the regular H-set (each left H-orbit in a right coset is regular). Its optimally erasable diagonal count is therefore
    |H|·(2[G:H]−2)=2|G|−2|H|.
The maximum is zero exactly for H=G. In particular, if G=(C_p)^r and only s<r listed frame changes can be tested, at least 2p^r−2p^s erasures evade their joint test; equality is attainable by independent choices. All r independent changes are necessary and sufficient to force zero. For G itself both regular copies have no third equal socket and no allowed erasure. This is an exact finite observability hierarchy, not a statement about the complexity of deciding whether a permutation set generates its group.
