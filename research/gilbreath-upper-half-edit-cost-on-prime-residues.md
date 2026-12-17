# Edit the residue sites rather than the intervening half-gaps

Extend [Lagrange's exact upper-half raw-gap decoder](https://github.com/eliottcassidy2000/math/blob/f785a8d5ef430d83f49503f63434e79bb3447929/research/gilbreath-upper-half-edit-witness-two-exceptions.md) to a different marked metric. The inputs are now the mod-four bits of the consecutive odd primes, not the half-gap parity bits. A residue bit flip changes up to two neighboring gaps. Nevertheless the optimum for an arbitrary prescribed exceptional word is still exact and cheap: after pairing the sites, integrate the syndrome and keep one global complement choice.

At prime 993893 and depths 1024,…,2047 the exact minimum residue-bit edits are **511, 467, 441**, allowing respectively zero, one, or two output exceptions. The optimal two use depths **1029 and 1535**. These differ from the optimal raw-gap edit locations and cost 422 in the linked report. At prime 406559 the residue costs are **486, 464, 448**; the two exception depths are 1095 and 1839. Neither metric says that the edited residues can be realized by replacing actual consecutive primes.

## Exact reduction and an edit witness

Let r_0,…,r_(2M) be the reversed residue tape, with r_i=(p_i−1)/2 modulo 2 in that reversed order, M a power of two. Put q_j=r_j+r_(M+j) for 0≤j≤M. The paired raw-gap bits are q_j+q_(j+1), 0≤j<M. Apply the subset Pascal transform P_M over F₂ to get the upper-half parity outputs. For exceptions E⊂{0,…,M−1}, put S=P_M 1_E. An unspecified common target color frees only the paired gap j=0, because P_M 1=e_0. Hence the prescribed constraint is exactly
```
q'_j + q'_(j+1) = S_j,        1≤j<M.
```
On q'_1,…,q'_M this has two complementary solutions. Each q_j in that list comes from a disjoint pair of residue sites {j,M+j}; notably q_0 is not constrained. Therefore the exact cost is min(w,M−w), with w the Hamming distance between the actual q_1,…,q_M and either one of the two target solutions. To realize it, use the better solution and flip the site M+j in every mismatching pair. Once this is done, the resulting j=0 paired gap selects the common output color. This does not move the target positions.

For fast optimization label coordinates q_j by j modulo M (so q_M is coordinate 0). A spike at u<M−1 contributes, **modulo the global complement**, exactly P_M e_(u+1) to the target paired-residue vector. The last spike u=M−1 contributes the boundary e_0. To see this, the generating polynomial of its gap syndrome is z^u(1+z)^(M−1−u) by Lucas. Integrate j≥1 with q'_1=0 by dividing S(z)−S(0) by 1+z modulo z^M, then rotate the result by one. For u<M−1 the resulting polynomial is z^(u+1)(1+z)^(M−2−u), up to the all-one vector when u=0. For u=M−1 it is the stated boundary spike. The formulas also follow respectively from the finite difference of the adjacent Pascal column and the last-coordinate endpoint equation. The e_0 pulse is disjoint from all the shifted ordinary pulses.

One can compute the best two exceptions by applying an integer superset transform to the signs of the rotated q-vector. The gain of two distinct shifted ordinary pulses j,k is G(j)+G(k)−2G(j OR k). The e_0 pulse adds its own sign with no overlap correction. Test both signs of the resulting weight by min(w,M−w); do not silently discard the boundary coordinate of the residue vector. Exhaustive physical residue edits at M=2,4 verified the formula for all 8,320 tape/target pairs.

The two edit metrics can separate even more strongly than on the named primes: take q_1,…,q_M equal to zero on the first half and one on the second. The paired gap tape then needs one flip for constant output, while reaching constant q requires M/2 residue flips. Such paired q can always be lifted to a binary residue tape, but this is not a claim about consecutive primes.

## Archive transfers

- [Trefoil and winding square blocks](https://github.com/eliottcassidy2000/math/blob/57d7bb6404e7be73ec53349bcdab6cb95409bdd5/05-knowledge/results/trefoil_winding_square_blocks_planar_metric_pell_20261209.md): two charts may preserve the governing relation while charging the physical displacement differently. Here passing from sites to adjacent gaps is exact, but Hamming cost is not transported.
- [Doubled primes and parity sheets](https://github.com/eliottcassidy2000/math/blob/57d7bb6404e7be73ec53349bcdab6cb95409bdd5/07-reflections/doubled-primes-as-parity-lift-s550.md): the two-sheet picture inspires using disjoint residue pairs and keeping their sole global complement, not choosing a separate color per pair.
- [Paley-to-cyclic filtration transport](https://github.com/eliottcassidy2000/math/blob/57d7bb6404e7be73ec53349bcdab6cb95409bdd5/05-knowledge/results/euler_filtration_transport_paley_to_cyclic_necklace_banks_20261212.md): the cyclic reindexing depends on the digit coordinate. Here Pascal integration is a shift of the spike address only with its final endpoint kept separately.
