# The exact sign receipt when a Gilbreath append crosses chambers

[The signed wheel quantum](https://github.com/eliottcassidy2000/math/blob/d98ab9056a9cf7a9eb7fa6a82744e27f1382137d/research/gauss-gilbreath-driver-unimodular-wheel-quantum.md) applies when both histories share their comparison signs. The following receipt also treats crossed append signs. It needs no chosen chamber for the historical inverse.

Fold a fixed append x against driver d_1,...,d_m, with x_j=|x_(j−1)−d_j| and signs s_j so x_j=s_j(x_(j−1)−d_j). Let a second driver d'_j differ coordinatewise by multiples of k and in total by zero, and let its append signs be s'_j. Ties can take either sign. Then
```
x'_m − x_m ≡ −2 Σ_{j:s_j≠s'_j} x_j · Π_{i>j} s'_i    (mod 2k).
```
Thus in the common append chamber the receipt is zero. In a different chamber one needs just the baseline residues x_j mod k at mismatched sign sites, together with the *edited* downstream sign. In particular crossed comparisons at multiples of k are invisible to the next bit.

Proof. Subtract the two signed recurrences. If D_j=x'_j−x_j, the forcing term from the driver is −s'_j(d'_j−d_j); the forcing term from the old path is (s'_j s_j−1)x_j, equal to zero or −2x_j. Propagate each term by the signed product of the later edited comparisons. Every multiplier on a driver difference is ±1, and these are equal on a multiple of k modulo 2k. So the total driver contribution is minus the total edit, zero by hypothesis. If a comparison ties, choosing the other sign may change individual terms but leaves their sum unchanged, as the subtraction derivation shows.

## The exact mod-four bit

For k=2, the signed product in the receipt is irrelevant. The old folded parity at row j is just p_j=x−Σ_(i≤j)d_i mod 2, a running parity sum on the named driver. Consequently
```
(x'_m−x_m)/2 mod 2 = XOR_{j:p_j=1} [s_j≠s'_j].
```
This bit can therefore be updated by XOR on the sign changes masked by odd fold parity. One flip at an odd site must change the bit, while two such flips cancel even if their depths differ. Neither the multiset of sign changes nor the unmarked parity path alone gives the pairing between these two datasets. For the existing zero-versus-four example with drivers (5,2,4) and (5,4,2) at x=3, the middle comparison is a tie in both runs and the eventual discrepancy is divisible by four, as the receipt predicts. The formula does not supply a bound on integer wall height; it specifies exactly the modular information carried across an append sign seam.
