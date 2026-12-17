# The exact ratio alphabet gives an unconditional constant against feedback

The [factorial alphabet bound](https://github.com/eliottcassidy2000/math/blob/377dd4f56f6cf19ce3d89850facc8eebb5833dad/research/gilbreath-one-ratio-capacity-eight-bit-threshold.md) gives Ω(log M) exact reports even for adaptive guards. The [adaptive-menu entropy converse](https://github.com/eliottcassidy2000/abstract-structures/blob/2fc432708312ebfbf7a30bad582033b419bd49a6/abstract-concepts/gilbreath-guard-entropy-adaptive-menu-strong-converse.md) reaches a stronger coefficient for a restricted prepared menu. Counting the exact single-row alphabet asymptotically gives an explicit coefficient **for unrestricted feedback**, without presuming a uniform posterior.

For θ∈{0,1/4,1/2,3/4} set
```
C_θ = Σ_(k≥1) log(1+1/k)/(k−θ),
C*  = (C_(1/4)+C_(3/4))/2 = 2.52949… .
```
The largest exact palette-ratio alphabet among allowed addresses and guards has log-size
```
(C*+o(1)) M/log M.
```
It follows that any decision tree recovering every abstract M-bit mask uses at least
```
(log 2/C* + o(1)) log M = (0.27402… +o(1)) log M
```
reports in the worst case. With fewer than (log 2/C*−η)log M reports the success probability on a uniform mask tends to zero exponentially, even for arbitrary adaptive guards and variable addresses. This holds before modular reduction.

## Count the image, not just the factorization envelope

Every row’s factors are a subset of one full arithmetic progression of step 4 through 4M, according to their residue modulo four, plus ignored ones. Conversely the full progressions appear at the four largest dyadic addresses (the 1 mod 4 progression includes an invisible factor 1, irrelevant to its answer alphabet). It is therefore enough to count the image of the unrestricted subset-product map for each progression.

For p>sqrt(4M), an available factor contains at most one such prime, and then with exponent one. Write N_p for the number of factors divisible by p. The large-prime exponent vectors take **exactly** ∏_(p>sqrt(4M))(N_p+1) different values: the corresponding site groups are disjoint so each exponent is selectable independently. Bounding all possible small-prime exponents by those in (4M)! contributes only O(sqrt(M) log M) to the logarithm of the image. Thus
```
log |image| = Σ_(p>sqrt(4M)) log(N_p+1) + o(M/log M).
```
This uses only counting, so it remains an upper bound on a conditional alphabet after earlier replies.

For the 0 mod 4 progression, N_p=floor(M/p). For 2 mod 4, the odd multiplier bound gives N_p=floor(M/p+1/2) (endpoints written as ≤4M). For a 1 or 3 mod 4 progression, N_p=floor(M/p+3/4) when the multiplier must be 1 mod 4 and floor(M/p+1/4) when it must be 3 mod 4. For p≡1,3 mod 4 the two are assigned oppositely. Consequently the four image constants are C_0, C_(1/2), and C* twice.

To see the constants, expand log(N_p+1)=Σ_(1≤k≤N_p) log(1+1/k). At fixed k the counting threshold is p≤M/(k−θ). The [prime number theorem modulo four](https://terrytao.wordpress.com/2009/09/24/the-prime-number-theorem-in-arithmetic-progressions-and-dueling-conspiracies/) assigns half of these primes to each odd class, whereas both classes contribute for the even residue progressions. The moving lower bound sqrt(4M) is negligible for fixed k. The tail of the resulting series is uniform: whenever the threshold is at least sqrt(4M), the elementary prime upper bound gives O(M/((k−θ)log M)) eligible primes, and log(1+1/k)=O(1/k). This is summably dominated after division by M/log M. Convexity of 1/(k−θ) in θ gives C*>C_(1/2)>C_0, proving the maximum.

## Feedback and approximate recovery

At any vertex of an adaptive decision tree the alphabet is bounded by the same maximum, irrespective of which masks have survived earlier answers. A depth-R tree therefore has at most exp((C*+o(1))RM/log M) leaves. It needs 2^M leaves for exact worst-case recovery, and at fixed ε below the coefficient the ratio of its leaves to 2^M tends to zero exponentially. If a leaf may accept Hamming error at most θM with fixed 0≤θ<1/2, multiply its capacity by the standard Hamming-ball volume exp((H(θ)+o(1))M), obtaining a strong converse below ((log 2−H(θ))/C*−η)log M. This remains weaker than the entropy coefficient for fixed banks, but has no menu restriction.

The [single-ratio eight-bit obstruction](https://github.com/eliottcassidy2000/math/blob/377dd4f56f6cf19ce3d89850facc8eebb5833dad/research/gilbreath-one-ratio-capacity-eight-bit-threshold.md) supplies the exact answer families; the [smooth-submask fixed-address bound](https://github.com/eliottcassidy2000/math/blob/fb6a8c040522d8698ecac0b860e77601edd976cf/research/gilbreath-fixed-address-exact-smooth-number-exponent.md) takes a complementary bottleneck by removing the large-prime labels; [Petersen rigidity](https://github.com/eliottcassidy2000/math/blob/c38a258a31dcd0e19b212d7064186b6e5f932eea/research/petersen-optimal-closed-bank-rigidity-and-stable-multiplicities.md) illustrates a separate exact alphabet/count comparison. No statement here computes a prime mask faster or bounds the arithmetic occurrence of a palette.
