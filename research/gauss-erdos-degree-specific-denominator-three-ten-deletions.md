# The six-site denominator-three repair needs exactly ten deletions

In the [degree-specific pair-bank repair](https://github.com/eliottcassidy2000/math/commit/bde9d5d260dd900ec5f4735010c08c6d7668b45c), start with the complete pair graph in every degree. For six sites and four channels with M=J−I (D=3), take an integral half-demand u with S=Σu_d≡1 mod 3 and min(M⁻¹u)>2. Ten named degree-pair deletions are **necessary and sufficient** to keep the price but allow an integral optimum. This counts a deletion separately in each degree. The example u=(693,616,504,396) fits.

## Scalar deletion cost

In any repair keeping the old price, let δ be the integer adjustment to the six loads in one degree. The retained graph must admit a fractional perfect matching; all edges of positive weight in one such matching have endpoint adjustments summing to zero. Thus the multiset of δ coordinates is symmetric under sign. Conversely, any sign-symmetric vector can be implemented by deleting precisely the pairs with negative sum: pair each positive entry with an equal-magnitude negative entry, and pair zeros among themselves. The remaining graph admits the resulting perfect matching of tight edges. With b positive entries, positive magnitudes multiset T, the deletion count is
```
choose(b,2) + b(6−2b) + #{(x,y)∈T×T : x>y}.
```
These terms count negative-negative, negative-zero and negative-positive edges. For b=1,2,3 the respective baselines are 4,5,3. A b=3 vector with unequal magnitudes costs at least 5.

The modular requirement is that at **every** site the sum of its four degree adjustments is 2 mod 3. Each degree contributes equal numbers of 1 and 2 mod 3 because it is sign-symmetric.

## Lower bound and witness

A single active degree cannot do it. With two active degrees, if one has b=1 the other must already have residue 2 at least four times, impossible. If both have b=2, their cost is at least ten. In any other two-degree case of cost at most nine, one degree has b=3 with all magnitudes equal: if there were two unequal b=3 degrees they already cost ten, as does an unequal b=3 plus b=2. The equal-magnitude vector is either all zero mod 3, or has three 1s and three 2s. Neither can be complemented to all 2s by a sign-symmetric second vector (in the latter case the complement needs three 1s and three 0s). If there are three active degrees with cost at most nine, each has cost three and equal magnitudes. A zero mod 3 reduces to the previous case. Otherwise each has three +1 residues. To sum to 2 mod 3 every site must then have exactly one +1 among the three degrees, requiring six rather than nine +1 residues. Four active degrees already cost at least twelve.

For the upper bound use the following two nonzero degree adjustments and set the others to zero:
```
( 0, 0,+1,+1,−1,−1)
(−1,−1,+1,+1, 0, 0)
```
Each costs five deletions; their coordinatewise sum is 2 mod 3 everywhere. The resulting x=M⁻¹y is integral. Its deviation from M⁻¹u in each coordinate is at most 5/3, so the stated positivity margin suffices. All deleted edges are exactly the five strict negative sums in each row, not entire matchings' complements. This does not assert that these comparison inequalities are realized by consecutive integers.
