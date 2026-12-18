# One Hasse packet and arbitrarily nested singleton centers: exact Smith profile

A complete Hasse packet of length h at a, together with simple reads at distinct b_i≠a, has a Smith normal form over Z_p controlled solely by the valuation tree of the marked centers. There is no tame bound on p or common-depth hypothesis.

Translate a to 0 and put c_i=b_i−a. The first h columns are unit pivots, since the Hasse reads at zero extract exactly those coefficients. Eliminate them from the singleton rows. The remaining square block has entries c_i^h c_i^j, with j=0,...,m−1.

Choose singleton labels one at a time. If S is the set already chosen, choose i outside S minimizing
```
h v_p(c_i) + sum_(k in S) v_p(c_i−c_k).
```
The successive minima, preceded by h zeros, are exactly the Smith exponents. Ties can be broken arbitrarily.

**Proof.** In the singleton block change the monomial column basis to the monic Newton basis N_j(X)=∏_(k<j)(X−c_{i_k}). This is an integral unitriangular change of basis. Order rows by the greedy choice. The resulting matrix is lower triangular; at step j the diagonal entry is c_{i_j}^h N_j(c_{i_j}). It divides every entry below it in that column by the greedy rule. Row elimination thus clears it integrally, without changing any subsequent column since the pivot row vanishes in all subsequent columns. The minima cannot decrease: each unchosen candidate receives an additional nonnegative valuation. Rescale the diagonal by units to obtain Smith form.

For the wild case p=2, put a=0, h=3 and singleton centers 2,6,8,24. Greedy losses are 3,5,11,15, and the full profile is (0,0,0,3,5,11,15). No two nonzero center placements with the same labeled valuation tree give different losses in this regime. The greedy price is a marked path sum, not a common-depth histogram; this is the p-adic analogue of keeping the shared-prefix lengths in a Ferrers address while forgetting the unit digits.

This extends the [common-depth tame histogram](https://github.com/eliottcassidy2000/math/blob/bd824b3ebf6bed21733e606653c5f2e592b09914/research/witt-many-center-tame-hasse-smith-by-jet-histogram.md) in a different direction from the [wild Fourier splitting on exact cyclic lifts](https://github.com/eliottcassidy2000/math/blob/a1da9c2882be43d1250ee7d726d415bf22ef4902/research/witt-cyclic-full-packet-fourier-all-jet-lengths.md). It does not cover clusters with multiple nontrivial jet packets, nor construct the global comparison object.
