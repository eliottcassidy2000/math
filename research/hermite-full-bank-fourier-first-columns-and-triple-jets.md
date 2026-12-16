# Full Teichmüller Smith spectrum: only the first columns are needed

Extend [Shannon's length-two Fourier split](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f229503887cddc8c521e41b379610a54174142e9/research/hermite-full-bank-length-two-smith-spectrum.md) and the [all-mark largest-slot formula](https://github.com/eliottcassidy2000/math/blob/cd706571cd7dfdcbf71dd147253a3901ada04474/research/hermite-full-teichmuller-cluster-sharp-largest-smith.md). The Fourier decomposition works at every jet length; for r≤p we prove a stronger exact compression of the resulting integral minors. It gives an explicit spectrum for triple jets at all odd primes.

Use an unramified DVR R of residue cardinality q=p^f, put L=q−1, and scale all q Teichmüller marks by d with k=v(d)≥1. With uniform jet length r, remove the r unit pivots at the zero mark. For jth Hasse rows at nonzero b, multiply by b^j; then the multiplicative Fourier transform is an integral isomorphism, since distinct Lth roots differ by units and L is a unit. The remaining rL columns split by degree modulo L into L square blocks
```
M_n[j,i] = binom(n+Li,j) d^(n+Li−j),   0≤i,j<r,   n=r,…,r+L−1.
```
That is valid for every r≥1; if a binomial vanishes its entry is zero. The full Smith list is r zeros and the sorted concatenation of the block lists.

## Exact first-column reduction

Let A_t(n) be the valuation of the gcd of all t-minors of M_n, with A_0(n)=0. For 1≤r≤p, the minimum is *always attained using the first t columns*. In particular, for t≤r,
```
A_t(n) = k[tn+L t(t−1)/2]
         + min_{0≤j_0<…<j_(t−1)<r}
           [ v(det binom(n+Li,j_h)_(h,i<t)) − k Σ_h j_h ].
```
The elementary exponents are A_t(n)−A_(t−1)(n). This reduces the number of determinant candidates in a block and order from binom(r,t)^2 to binom(r,t), and the formula works even when the bottom-row minor is no longer optimal. More generally at arbitrary r the same reduction holds for any t if the bottom-row, first-column binomial determinant has valuation ≤Lk.

**Proof.** All terms in a fixed minor have pure d power equal to sum of its column degrees minus sum of row indices. The least possible pure exponent uses the first t columns and the last t rows. Its integer binomial determinant, up to sign, is
```
∏_{i=0}^{t−1}(n+Li)_(r−t) · L^{t(t−1)/2} · ∏_{i=1}^{t−1}i!
/ ∏_{j=r−t}^{r−1}j!.
```
This follows by dividing out the row factorials and the common falling factorial in each column, leaving consecutive monic degrees and therefore a Vandermonde. Every competitor with noninitial columns has at least L additional pure d powers, and its binomial determinant is integral. Thus the stated valuation criterion suffices. For r≤p all row factorials are units. The t falling factorial strings have length r−t≤p−1 and entries between 1 and rq−1≤p^{f+1}−1, so each includes at most one multiple of p, of valuation at most f. If t=r the numerator contribution is zero, otherwise the valuation is at most tf≤(p−1)f≤p^f−1=L≤Lk. This proves the reduction even at r=p and k=1.

## Length three, all odd p

Each character starts at n∈[3,q+1]. Write m=n+L. The three determinantal valuations are given without any determinant search:
```
A_1 = nk − max{0, k−v(n), 2k−v(n(n−1))}
A_2 = (2n+L)k − max{k, 2k−v(n+m−1), 3k−v(nm)}
A_3 = (3n+3L−3)k.
```
The first line evaluates the first column. The two-column integer minors, up to sign, are L, L(n+m−1)/2 and Lnm/2 from the derivative row pairs (0,1), (0,2), (1,2). Since p is odd the denominators are units. The three-column determinant is a unit times d^(3n+3L−3). At p=3, at marks 0,3,−3, the full length-three list is
```
0, 0, 0, 2, 3, 4, 5, 6, 7.
```
At q=3 and n=3, rows (0,2) tie the bottom pair for the minimum 2-minor. At q=9 and n=9 with k=1, the minimum 2-minor uses rows (0,2) *strictly*: its valuation is one lower than that of the bottom pair. The Fourier shells themselves are exact; the cheapest row cut cannot always be taken at the bottom.

**Replay.** Direct exact integer enumeration of every minor in each character block agreed with the first-column restriction at (p,q,r,k)=(2,4,2,1),(3,3,3,1),(3,9,3,1),(5,5,4,1),(5,25,5,1),(7,7,7,1). This is only a check of the general proof above.

## Archive moves applied

- [Petersen deletion-code extra list at 5](https://github.com/eliottcassidy2000/math/blob/6dce847bde84838342374a6d98223ec2cd4a61c9/research/petersen-torsion-code-two-error-list-and-weight-hierarchy.md): special characteristic defeats the generic support minimizer. Here the row pair (0,2) is the exact replacement, not an analogy between the two underlying lattices.
- [Signed Fermat rail](https://github.com/eliottcassidy2000/math/blob/4a64bc6e6424a039c0bff416476a0bb4f800c533/research/fermat-signed-rail-factor-and-crt-wedge-repair.md): separate a forced large step from the correction it can afford. Here the gap Lk prevents any skipped initial column from improving the optimum, while row costs can still tie or change.
- [K4 toothpick/two-switch Hamilton counts](https://github.com/eliottcassidy2000/math/blob/18498bd5d5c916583c1859bdf5507c3065fc1ac3/research/k4-toothpick-chan-pak-and-signed-partner-read.md): a named overlap term can change which construction is best at fixed order. Here the precise overlap is the middle row minor L(n+m−1)/2.

No identification of the original Witt packet or a cross-prime height result is assumed.
