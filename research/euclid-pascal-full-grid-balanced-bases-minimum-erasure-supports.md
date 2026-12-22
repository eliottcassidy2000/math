# Pascal full-grid balanced bases and every minimum harmful erasure

Extends [our weighted Pascal-trie polynomial](https://github.com/eliottcassidy2000/math/blob/5cc51b8d6d4fe42ccb2009e8767b6bc251e40e8d/research/euclid-pascal-trie-weighted-bases-and-erasure-polynomial.md) and [Shannon's clustered positive-Smith erasure theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/83dd04344b052e4421fde17053e95a003d1aaed2/research/shannon-project03-clustered-positive-smith-erasure-polynomial.md).

## Complete grids: all balanced bases, and the integral comparison

Take N=p^L addresses 0,…,N−1, d≤N rows binom(j,i) mod p, i<d. A d-element column set is a basis iff its occupancy counts among all residue classes modulo p^k differ by at most one for every k≤L.

Proof by induction, trivial for d=0 or N. Write d=aP+b, P largest p-power≤d. The Pascal-trie basis theorem requires exactly a or a+1 distinct next digits within each low residue mod P, with the b extra residues forming a basis of the smaller b-row bank. At any earlier modulus p^k≤P the counts are aP/p^k plus the occupancy of those extra residues. Hence the earlier counts are balanced iff the smaller set is balanced at every digit. At higher moduli, distinctness mod pP makes all counts 0 or 1. Conversely balanced counts enforce each of these requirements. This covers grids with N>pP, for which higher-address copies are physically named but identical columns.

A subset preserves full rank iff it contains such a balanced d-set. Shannon's theorem on J=c+p^a{0,…,p^L−1}, a≥1, d≤p², says preserving the complete integral Smith spectrum is equivalent to containing a balanced r-set, r=min(d,N). Thus **every erasure mask** preserving the positive-Smith spectrum of that clustered grid is the very same mask preserving rank on the corresponding flat finite-field grid. All coefficients of the erasure polynomials agree, not just the first harmful threshold. This does not equate Smith factors themselves, or extend the integral theorem beyond its stated range.

## Exact smallest harmful supports at all prime-power lengths and depths

For d=N the minimum harmful erasure size is 1 and every singleton fails. For 1≤d<N let P=p^floor(log_p d), n0=pP, d=aP+b, 0≤b<P, 1≤a≤p−1, and t=N/n0.

If a<p−1:
- minimum harmful size = t(p−a+1);
- all minimum harmful masks choose a low residue mod P, choose p−a+1 of its p next digits, and erase every one of the t copies of those sites;
- exactly P binom(p,a−1) masks.

If a=p−1:
- minimum harmful size = 2t;
- put Q=least p-power≥n0−d;
- all minimum harmful masks erase two distinct addresses in [0,n0) congruent mod Q, and every t copy;
- exactly Q binom(n0/Q,2) masks.

Proof. An erasure set is harmful iff it contains the support of a nonzero linear combination of the d rows. Every such word repeats t times by Lucas. In the core of length n0, fixing a low residue gives a polynomial in the next digit, degree≤a. Lower a coefficients are arbitrary independently at every residue. Its top coefficient is a word from the smaller b-row Pascal code on P residues. If the top vanishes, nonzero evaluation needs at least p−a+1 sites in its fiber; choosing a single fiber and a polynomial with a−1 prescribed roots attains it. If top is nonzero, at least two fibers are active (proper b<P row span cannot contain a weight-one word because the omitted last column of the inverse Pascal matrix is everywhere nonzero). Each has ≥p−a nonzero values, so weight≥2(p−a). For a<p−1 this is strictly larger than p−a+1. This proves the first case.

For a=p−1, weight two is attained by a single fiber. To classify every two-site support, use the inverse full Pascal matrix: its entry (j,i) is (−1)^(i−j) binom(i,j). A word supported at x,y belongs to first d rows iff coefficients after multiplication by this inverse vanish for i≥d. The last index i=n0−1 has the same nonzero entry at all j by Lucas, so the two values must be negatives. Let i=n0−1−h, 0≤h<n0−d. The digit identity binom(p−1−h_t,j_t)≡(−1)^j_t binom(h_t+j_t,h_t) mod p yields equality tests
    ∏_t binom(h_t+x_t,h_t) = ∏_t binom(h_t+y_t,h_t).
For h=p^t within range this forces x_t=y_t. Conversely all tests use only those low digits, so their agreement suffices. Exactly the same residue mod Q is required. This proves every support in the second case.

Exhaustive enumeration of all nonzero coefficient words for p=2,3,5,7, p-power N≤81 and p^d≤65,536 verified both minimum distance and distinct minimum support counts in all 115 parameter pairs.

Examples: N32,d27,p2 gives 48 two-erasure sets (same mod8); N128,d127,p2 gives all 8128 pairs. N27,d8,p3 gives 36 six-erasure supports, namely two low core sites each repeated three times; this agrees with Shannon's clustered integral example for every mask. N81,d10,p3 gives 9 minimum supports of size9, one complete digit fiber repeated three times.

## Archive connections

- [S132 half-order folding and anti-involution centralizers](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S132.md) distinguishes physical labels from repeated observable values; the core lift keeps all copy names.
- [S223 all-k 3-adic root-change factors](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S223.md) suggests reading the actual digits rather than extrapolating a small valuation table.
- [S257 sharp two-seam Gram versus four-seam failure](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S257.md) motivates classifying minimum supports, not merely their size.

These are exact finite-field and scoped clustered integral results, not an infinite Gilbreath, Rule30, or absolute-shtuka theorem.
