# Arbitrarily many shifted Gilbreath bands can form one minimal compatibility circuit

The [two-band overlap law](https://github.com/eliottcassidy2000/math/blob/0e500fc812d746d9a97c34b96a723e55fe42eb9f/research/gilbreath-two-shifted-arbitrary-depth-parity-bands-rank.md) and [common-start many-band law](https://github.com/eliottcassidy2000/math/blob/c4829749346cfdd490bea44767eda30fc3ce0635/research/gilbreath-common-start-arbitrary-depth-parity-pascal-rank.md) give exact local checks. For shifted bands, no fixed-size collection of those checks suffices. There are **2^k+1** bands of any prescribed common width L for which every proper subcollection is independent, but the whole bank has exactly L independent compatibility equations. This holds across arbitrary initial depths, not just the two-lag dyadic comparison.

## Construction and proof

Write X for the site shift and Y=1+X. Let s,a≥1 and choose B a power of two with B≥L, and k≥1. Take the shallow bands at marked starts
```
s, s+B, …, s+(2^k−1)B,
```
all of depth a−1. Add one deep band at start s and depth a+(2^k−1)B−1. If lower reports are b_(i,j), 0≤i<2^k and 0≤j<L, and the deeper reports are c_j, then the exact equations are
```
c_j = XOR_i b_(i,j)       for j=0,…,L−1.
```
Indeed Y^((2^k−1)B)=(1+X^B)^(2^k−1)=Σ_(i=0)^(2^k−1) X^(iB) over F₂. The shallow rows are a common nonzero factor X^sY^a times distinct monomials X^(iB+j); width L≤B prevents exponent collisions. Thus all of them are independent. Each deep row is exactly the sum of the shallow rows with the same j. If any shallow band is omitted, the formerly hidden block supplies a distinct monomial for each retained deep row, proving independence for that subcollection. If the deep band is omitted, independence is immediate. In either case all smaller subcollections are independent too.

For constant bands the one condition is that the deeper bit is the XOR of all lower bits. For example the four shallow width-30 bands at starts 1,33,65,97 and depth 127 force the width-30 band at start 1 and depth 223 to have their XOR bit. All five possible four-band tests miss a disagreement with that rule. Under the fair independent site-bit model the probability of each compatible joint report is exactly 2^(−2^k L); arbitrary words, not only constants, are allowed. For actual primes this remains a deterministic parity necessity, not a density assertion or a constraint on nonbinary heights.

The [curried Pascal atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) suggests keeping every clone address rather than just the aggregate. This is an exact finite witness for why pairwise checks, or even all tests on any bounded number of shifted bands, can miss a prime-residue obstruction. It does not provide the rank of a general arbitrary-band collection or prove Gilbreath.
