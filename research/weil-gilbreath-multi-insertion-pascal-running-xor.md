# The all-order Pascal interaction of marked site insertions

**Proved for parity, with arbitrary fixed labels between optional sites.** This extends the [four-state Pascal identity](https://github.com/eliottcassidy2000/math/blob/f981d08bafcb9edf5eb65ac1b54eb5df4a3c6b34/research/erdos-gilbreath-silent-switch-pascal-integration.md). Its strict-running-XOR law compares two *incremental* changes in the symmetric gap case. What follows concerns the joint XOR of all occupancy states and has no symmetry hypothesis.

Start from any finite list of ordered odd labels with fixed first and last labels. Within it choose k named optional labels in order. For masks S⊆{1,…,k} let W_S(z) denote the formal Pascal series of the half-gap parity word when exactly S is inserted, read from its own initial vertex. Then over F₂,
```
XOR over all S of W_S(z)
    = (1+z)^(-(k−1)) · (W_{last only}(z) + W_empty(z)).
```
Thus the full mixed interaction is determined by the singleton effect of the **rightmost** optional label, followed by k−1 inclusive running XOR operations. For a physical triangle retain only depths shared by all the relevant words. From the right edge the leftmost optional label plays the same role. The individual insertions and lower-order effects are not determined by this formula.

## Cancellation proof in vertex coordinates

Give an odd integer v the label (v−1)/2 mod 2. Let F_S(z) encode the resulting vertex parity word. Since the first vertex is fixed, the generating polynomial for half-gap parity is G_S=(1+z^-1)F_S+z^-1F_S(0), with the formal negative powers canceling. Under mixed XOR the fixed first coefficient disappears.

Let r be the number of fixed vertices strictly before the last optional label, let that label be b, and let R(z) encode its fixed suffix (the first fixed vertex after it has exponent zero in R). In the mixed XOR, every term belonging to a fixed vertex left of the last optional site cancels, by toggling any later optional site; the same is true for contributions of an earlier optional site when it is included. The last optional site contributes z^r b(1+z)^(k−1), since choosing each earlier optional site shifts its index once. The fixed suffix contributes z^r R(z)(1+z)^k. Hence the full vertex interaction is (1+z)^(k−1) times the singleton rightmost effect. The same holds for G_S; then the Pascal substitution P(G)(z)=(1+z)^−1G(z/(1+z)) transforms multiplication by 1+z into division by 1+z.

For k=2 this is *inclusive* integration of the rightmost singleton, generalizing the four-state cross-effect rather than replacing the strict incremental formula. Three optional sites give (1+z)^−2=(1+z²)^−1: only even-delay copies of the singleton interaction enter. In general the impulse at delay n is binom(n+k−2,k−2) mod 2 for k≥2, or equivalently the indicator n AND (k−2)=0. If the singleton effect is nonzero, multiplying by a series with constant term 1 preserves the very first affected depth. There is no new earlier parity effect created by raising the interaction order.

Exact integer-XOR replay over 512 underlying vertex parity words on nine labels and k=1,…,4 checked 2,048 identities with separated optional positions 1,3,4,7, through 32 formal coefficients. Arbitrary such bit assignments with ordered odd labels are possible by spacing the labels; we impose no primality.

The [four-state two-prime fence](https://github.com/eliottcassidy2000/abstract-structures/blob/ab8e917cfd3ce0fc8fb7297a1221a7a5042c85d0/concepts/local-update-global-read/gilbreath-four-state-two-prime-rectangular-fence.md) addresses a separate question: allowing all masks via fixed compositeness witnesses. The [integer unequal-splice wake](https://github.com/eliottcassidy2000/math/blob/94028b006e6c1e8f7b8fbfcd9aa2ee8e46512c48/research/gilbreath-two-unequal-splices-sharp-wake-uncertainty.md) shows why parity interactions do not encode heights. The [third shared tournament read](https://github.com/eliottcassidy2000/math/blob/e2f197c1934aa53ddbef9988da03df9d816c8fbd/research/tournament-shared-carry-module-profile-and-rank-three-separation.md) provides the contrasting dependency law: there a third view can separate equal two-view data, whereas the fully mixed Pascal effect introduces no independent left-root datum past the latest singleton. None supplies true prime adjacency.
