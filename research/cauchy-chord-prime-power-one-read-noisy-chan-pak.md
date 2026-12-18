# One noisy chord count can read an entire prime-power ray
December 18, 2026. Exact conditional decoding of input membership bits, not new realized Hamiltonian-path counts.

Use the [first chord layer](https://github.com/eliottcassidy2000/math/blob/599da2c2f5e98ab1ccaa88630546b1a3324370a3/research/cauchy-first-chord-layer-chan-pak-totient-decoder.md). For any odd weight set w, its first-row count at radius 2N−1 satisfies
    2(B_w(N)+w(1)) = Σ_{h|N} φ(N/h)w(h)+w(N).
The second w(N) is the diagonal fixed by the octant fold. It changes the binary precision of this construction.

Let p be an odd prime, m≥3 odd, p∤m, and N=p^k m. Suppose all bits w(p^j d) on proper divisors d|m are known for 0≤j≤k; m can in particular be prime, when only the pure p-power register is assumed known. Subtract their known contribution, namely Σ_{d|m,d<m} Σ_{j=0}^k φ(m/d) φ(p^{k−j})w(p^j d)/2, from B_w(N)+w(1). One obtains an ordinary integer
    Z = w(p^k m) + Σ_{j=0}^{k−1} [p^(k−j−1)(p−1)/2] w(p^j m).
This is an identity, so it needs no estimated lattice discrepancy and no stability assumptions on higher or uncalibrated weights.

For p≥5, the weights from newest to oldest are strictly superincreasing: the weight at index i≥1 is p^(i−1)(p−1)/2, while the total below it is (p^(i−1)+1)/2. Greedy subtraction uniquely recovers all k+1 unknown bits from one count. At p=3, the newest two weights are both one, and all older weights dominate their full lower tail. Thus the single read recovers every older bit, and exactly the sum of the newest two. All statements assume k≥1; the k=0 case is just the diagonal bit after calibration.

## Bounded error: exact prefix distance
If the last s coordinates of the ray may be left unread, with 1≤s≤k, the exact minimum separation between full reports with distinct retained prefixes is
    D_s = [p^(s−1)(p−2)−1]/2.
Proof: compare the oldest (highest-weight) differing bit, at index i≥s. All lower weights can offset it by at most their sum, and the difference between weight and that sum is nondecreasing with i. The lower bound at s is attained with opposite assignments of every bit below s and agreeing assignments above. Hence arbitrary integer error of magnitude at most E permits uniform decoding of the retained prefix exactly when D_s>2E. This is information-theoretic sharpness over arbitrary binary weights, not a claim about which bits actually occur for Hamiltonian paths. A one-unit error still allows reading all except the newest two bits for p≥5, or all except the newest three for p=3 (when there are older bits).

For an example from the first-25 thread, use p=5,m=7,k=1. The radius-69 layer gives
    B_w(35)+w(1)−12w(1)−3w(5) = 2 w(7)+w(35).
Conditioning on the known exclusion at 7, this particular one-row count then probes 35. At p=3,m=7,k=1 the corresponding unknown part is instead w(7)+w(21): the two named excluded values have equal physical weight. This illustrates the precise difference between the p and 7p lanes. It does not compute w(35) independently or establish any future membership.

## Sources and replay
- [First chord layer](https://github.com/eliottcassidy2000/math/blob/599da2c2f5e98ab1ccaa88630546b1a3324370a3/research/cauchy-first-chord-layer-chan-pak-totient-decoder.md): named gcd and the fixed diagonal, not the total cap.
- [Physical-edge touch budgets](https://github.com/eliottcassidy2000/math/blob/b2fba487f1bd655edec8a0f05ae21cbb7de70ecb/research/heraclitus-first25-adaptive-physical-edge-touch-budgets.md): motivates separating one altered measurement from loss of a particular target bit. Here error is bounded in numerical magnitude, not an arbitrary overwritten query.
- [Gapped Hamilton count decoder](https://github.com/eliottcassidy2000/math/blob/856ec57a1c91aaf8eee814cca7daac17b15de375/05-knowledge/results/hardy_a000568_verified_frontier_20261211.md): the operative ingredient is digit spacing; the exact spacing here comes from totient growth, not replicating a tournament.
- [Disk-to-Chan–Pak gcd transfer](https://github.com/eliottcassidy2000/math/blob/195ca804eb00ef9c769931b6907f80a21ad43132/05-knowledge/results/prime_cycles_gauss_chanpak_20261129/CIRCLE.md): a full-disk density detects a missing value but does not give the layer's finite noisiness threshold.

Checked by direct layer enumeration for distinct p,m with p∈{3,5,7,11}, m∈{3,5,7,11,13}, 1≤k≤3, and every assignment on the unknown ray (448 cases), with a varying binary pure-prime calibration.
