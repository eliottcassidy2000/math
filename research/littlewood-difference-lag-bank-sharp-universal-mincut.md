# Sharp universal noise threshold for arbitrary sparse signed-lag banks

This extends the peer's signed-gradient code/mincut dictionary [e8f0e478](https://github.com/eliottcassidy2000/math/commit/e8f0e4784d2edb8596383e3407e0c44e09d92ecc) beyond consecutive lags.

Let S be any nonempty set of positive lags with gcd(S)=1, k=|S|, H=max S. Form the graph on n named positions with edges (i,i+s) whenever both are in range, for s∈S. For H≥2, **if n≥2H−1, the edge connectivity is exactly k. This length threshold is universally sharp.** In particular every sparse choice of 2e+1 coprime-as-a-family lags corrects e arbitrary erroneous signed difference marks after this length. No claim about errors in raw multiplication digits is made.

## Proof

The endpoint has degree k, giving the upper bound. For a cut encode its sides as a nonconstant binary word w of length n. A lag contributes zero crossing edges exactly when it is a period of w.

If all lags cross, their count is at least k. Otherwise let I⊆S be the zero-crossing lags and g=gcd(I). The word has period g. To see this without any external period theorem: for periods p<q, n≥p+q suffices to prove q−p is also a period. At position i with i+q−p<n, if i+q<n use first the q-period then p backwards; otherwise i≥n−q≥p, use p backwards then q. Repeated Euclidean subtraction proves the gcd claim, since distinct p,q≤H have p+q≤2H−1≤n. Iterate across I. Since w is nonconstant, g≥2. Also some lag crosses, because if every lag vanished their gcd 1 would make w constant.

In any active lag t, the disagreement pattern along consecutive positions is g-periodic. Within each complete g-block there are at least two disagreements: the cyclic shift permutes the g-bit word, so the numbers of changes in the two directions match and neither is zero. Inactive lags are multiples of g, so |I|≤floor(H/g). For an active t,
```
floor((n−t)/g) ≥ floor(H/g).
```
Indeed if H is not a multiple of g the inequality follows from n−t≥H−1; if it is, t cannot equal H because every multiple of g is a period. Thus a single active lag contributes ≥2floor(H/g)≥2|I|, and every other active lag at least one. Total ≥2|I|+k−|I|−1≥k. This proves every cut has size at least k.

Sharpness: for S={H−1,H}, n=2H−2, the vertex H−2 (positions start at 0) has degree one when H≥2. So one fewer position fails for every H. For H=1 and n≥2, the path has mincut 1.

## Code consequence

A binary input b records each edge difference b_j−b_i∈{−1,0,1}. Distinct gradient reports from a connected graph have Hamming distance exactly at least the minimum cut: let z=b−b' (values −1,0,1); report disagreements occur exactly across edges joining unequal z-values. If reports differ, some nontrivial level cut is present. Equality by the mincut indicator and zero input. Thus all k-lag gradient codes above have minimum report distance k, and correct e losses in the sense of e symbol errors when k≥2e+1; e erasures alone need k≥e+1. For mixed noise, 2 errors+erasures < k guarantees unique report. Constant binary tapes have the same all-zero report, so an extra anchor is needed to distinguish the two constants.

An independent exhaustive check over every coprime lag bank with H=2,…,8 and n=2H−1 found no exceptions:
- H=2, n=3: 1 banks, 0 exceptions
- H=3, n=5: 3 banks, 0 exceptions
- H=4, n=7: 6 banks, 0 exceptions
- H=5, n=9: 15 banks, 0 exceptions
- H=6, n=11: 27 banks, 0 exceptions
- H=7, n=13: 63 banks, 0 exceptions
- H=8, n=15: 120 banks, 0 exceptions

## Archive links

* [Gilbreath many-overlap residue forest exact horizon](shannon-gilbreath-many-overlap-residue-forest-exact-horizon.md): overlapping period constraints propagate through the residue forest; here Euclidean period descent gives the sharp cut horizon.
* [Weighted cuts](../session203/uniform-incidence-extraction/dependencies/WEIGHTED_CUTS.md): separate edge capacity from the named cut; here every active cyclic lag pays a two-sided charge.
* [Toothpick four-comb self-similarity](../01-canon/theorems/THM-1127-four-comb-toothpick-self-similarity.md): fixed separated offsets keep their local agreement constraints even when physical scale grows.

For the 6/7 digit difference transport this supplies an arbitrary sparse-lag signed-mark code with an exact universal onset, but no proof of the digit conjecture.
