# Any prescribed first differing order in a finite prime wheel

For k≥2 choose a prime P>2^(k−1) and a finite cutoff B≥P. Two sets of holes with the single mark 0 can have identical summed j-hole survival probabilities for all j<k, at every cutoff through B, yet differ at order k at every cutoff from P through B.

Split i=0,…,k by parity, making binom(k,i) groups of size i+1 in the corresponding list. Each list has 2^(k−1) groups and the same total H of holes, by the k-th finite difference of a linear function. For each list give the groups distinct nonzero residues mod P and put every hole at residue 0 modulo every other prime through B. CRT gives this with distinct positive representatives by adding multiples of the entire primorial.

Before P all holes survive conditional on the mark; from P through B at most one group is hit, and all nonzero residues at P are equiprobable. Thus for U the surviving count its generating polynomial is
```
[(P−1−2^(k−1)) z^H + Σ_(i of chosen parity) binom(k,i) z^(H−1−i)]/(P−1).
```
The even-minus-odd difference is exactly z^(H−1−k)(z−1)^k/(P−1). The coefficients around z=1 are the summed named survival scores. In particular the k-th score differs by exactly 1/(P−1). The cubic case uses the old (1,−3,3,−1) filter as multiplicities of real residue groups rather than signed weights in a statistic.

The offsets are chosen for B, and the construction need not distinguish the fraction of *completely guarded* phases. It is an arbitrary-order obstruction for the finite count law. This is distinct from the smaller fixed-offset [second](euler-wheel-first-order-tie-248.md) and [third](gilbreath-wheel-third-order-tie-two-disjoint-prime-marks.md) order full-fence examples that already work for arbitrarily large cutoffs. No prime occurrence is asserted.
