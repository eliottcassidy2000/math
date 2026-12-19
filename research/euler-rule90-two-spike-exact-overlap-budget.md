# The exact retag count for two equal isolated spikes

This extends [the single-spike retag count](euler-gilbreath-spike-exact-retagging.md) and complements [the space–time limit](hadamard-rule90-retag-spacetime-transport.md). Start with equal positive spikes separated by 2m sites (m≥1) on the integer line. Through output row 2^(k+1), the exact two-line retag budget is
```
 2·3^k − 2 I_m(k).
```
For m<2^k, let its k binary digits be b_0,…,b_(k−1), low first. Then
```
 I_m(k) = (1,0) A_(b_0)…A_(b_(k−1)) (1,0)^t,
 A_0 = [[3,0],[1,1]],   A_1 = [[1,1],[0,3]].
```
If m≥2^k, I_m(k)=0. In particular if m=2^s and k≥s+1, the budget is 3^k+3^s exactly. At the same separation but k≤s the two spikes still cost 2·3^k.

Every even row is supported on a single site parity, so each positive site produces two adjacent odd-row children. Exactly one retag per such parent suffices by alternating lines along each odd-row run, and is necessary before the children are compared. Thus the budget is the sum of even-row support sizes. At row 2j the compressed support is the symmetric difference of the binary submasks of j and its translate by m, since (1+z)^(2j)=(1+z²)^j in F₂[z]. The separate sizes sum to 2·3^k. The overlap summed over j<2^k counts all i,i+m that are both submasks of j. For fixed i,i+m<2^k this contributes 2^(k−popcount(i OR (i+m))).

Scan i and i+m low bit first, carrying the addition of m. Each digit pair has weight 2 when both bits are zero (j has a free bit), and weight 1 otherwise. Summing over the two choices for the next bit of i gives the two displayed transition matrices, with initial and final carry zero. For m=2^s the product is A_0^s A_1 A_0^(k−s−1); the first column of A_0^h is (3^h,(3^h−1)/2)^t. Therefore I_m(k)=(3^k−3^s)/2 for k≥s+1.

More generally, if m has binary length ℓ and (u,v) is the row product through its ℓ digits, then for k≥ℓ the budget is exactly (2−(2u+v)/3^ℓ)·3^k+v. This prices interference rather than just the limiting profile: the first overlap scale and the eventual leading coefficient both depend on the marked separation. No claim about the distribution of retags in actual prime windows follows.
