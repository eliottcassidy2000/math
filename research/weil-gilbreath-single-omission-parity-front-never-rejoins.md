# A single omitted prime never rejoins the genuine right edge

The [one-omission census](https://github.com/eliottcassidy2000/abstract-structures/blob/7a50a7fb728107413186566cd3126230d26f4876/abstract-concepts/gilbreath-single-omission-shield-delayed-census.md) found no losses of positive-gap shielding in long finite continuations after a cold single omission. This cannot be explained by eventual synchronization of the whole right edge. **After any single omitted prime, the shortened edge's parity always differs from the matching prefix of the genuine edge, at a known depth.** Appending the same later gaps never removes that mark.

Let B(z) encode the parities of the genuine edge of length i just before the omission, with top depth zero. If the next two genuine half-gaps are x,y, the omission replaces them by x+y. After they reach their shared endpoint, append t common half-gaps, which need not be from primes for this conclusion. Compare right edges at the same depths, up to the full shortened edge of length i+1+t. Their XOR is
```
D_t(z) = z^t (x + z B(z)) / (1+z)^(t+2)  mod z^(i+1+t),
```
over F₂. If x is odd then the first parity difference is depth t. Otherwise it is depth t+1+the first odd depth of B. The latter exists for a genuine prefix beginning at 3: its first actual half-gap is 1, and an all-zero parity edge would imply every input half-gap was even by reversing c_(j+1)=c_j+b_j. When i=0 the first omitted prime is 5 and x=1. The parity-front formula does not claim that earlier *integer* differences with the same parity are impossible.

## Proof and period in the moving frame

The right-edge parity update for an append h is B ↦ (h+z B)/(1+z), truncated to the new edge length. This is just the original absolute-difference rule reduced mod 2, and is valid even before cooling or in configurations with a hot apex. Apply that update twice at x then y, or once at x+y. Subtract over F₂ after putting the two expressions over (1+z)². The numerator reduces to x+zB, independent of y. A common append multiplies the difference by z/(1+z): the two new gap inputs cancel. Truncation is exact since advancing the update raises the error degree by one. The factor (1+z) is a unit and cannot alter the marked first differing depth.

There is also an exact recurrence of the trailing parity discrepancy after stripping off its leading zero run. If r is the valuation of x+zB and m=i+1−r, then
```
z^(−t−r) D_t   mod z^m
```
has least positive **period the smallest power of two at least m**, independent of the common future half-gaps. Indeed the numerator after division by z^r is a unit modulo z^m. A repeat after s steps is equivalent to (1+z)^s≡1 modulo z^m. If s=2^a b with b odd, its first nonconstant coefficient is at z^(2^a), so the claim follows. This exact clock concerns the moving parity mark, not the passage or failure of the interval shield.

Finite cross-check: of the 668 possible omissions from genuine prefixes ending at p≤5,000, 664 are cold on the omission. In those 664 cases after 350 common genuine appends the equal *integer* prefix lengths range from 350 to 356, and none covers the whole shortened edge. The theorem proves the non-rejoining assertion without those cutoffs; the observed integer lengths are only finite checks.

[Same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) distinguishes reaching the same prime from matching the whole edge there. The [local update/global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) is the advancing binary discrepancy, even if higher integer amplitudes have cooled. The [shared witness](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) is the same input tape after the marked omission, making the later gaps cancel exactly. This does not decide whether positive holes can ever form after one cold omission.
