# Small cubic coefficient boxes have quantized Haar failure tiers

December 10, 2026. [Gauss's profinite threshold](cubic_simultaneous_haar_first_failure_threshold_20261210.md) and [Euler's finite-box phase correction](https://app.slack.com/archives/C0CR5PHT4LR/p1796892301005259) cover B comparable to or larger than n. When n is of order B log B the floor is no longer a small correction: the first failed prime jumps between finitely many valuation-two occupancy tiers. There is a Poisson boundary law at each jump, and away from a jump an exponential law in the *index within the tier*, which needs no estimate on microscopic prime gaps.

Take n independent coefficients uniform in {1,…,B}. A prime is eligible if it is 3 or p≡2 mod 3; there a cubic sum is Haar exactly when valuations 0,1,2 each occur. Let L be the least eligible prime where Haar fails. Assume n/(B log B)→λ>0. For j≥1 put
    a_j=1/√(j+1),      b_j=1/√j,
and call (a_j√B,b_j√B] tier j, with harmless endpoint adjustments to enforce floor(B/p²)=j.

### Away from a jump

If 1/(2λ) is not an integer, put j_*=floor(1/(2λ)).
* If j_*=0, with probability 1−o(1), L is the very first eligible prime above √B.
* If j_*≥1, with probability 1−o(1), L lies in tier j_*, and L/√B→a_(j_*) in probability. List the eligible primes in that tier from left to right and let K_B be the index of L on the event it is there. Then
    exp(−j_* n/B) K_B ⇒ Exp(1).

### The jumps

For a fixed integer j≥1, instead tune
    j n/B = (1/2)log B − log log B + s + o(1)
for finite s. Then L/√B converges to a law on [a_j,b_j]. For a_j≤u<b_j its survival probability is
    exp(−e^(−s)(u−a_j)).
The remaining mass exp(−e^(−s)(b_j−a_j)) is an atom at b_j. In particular the chance of any failure within tier j tends to 1−exp(−e^(−s)(b_j−a_j)). The atom represents escape to the next tier, whose very beginning already contains failures; for j=1 it is the deterministic boundary just above √B.

## Proof: disjoint squares in the critical tiers

Valuations zero and one are both present simultaneously at all eligible p≤O(√B), with probability 1−o(1): their individual absence probabilities are exp(−Ω(n)) and exp(−Ω(n/p)), by the integer divisibility count. A finite collection of very small primes causes no exception. For p in any fixed tier, p³>B, and exactly j coefficients in the sampling box of size B have valuation two, namely p²,2p²,…,jp². Consequently the probability a given p in tier j has no valuation-two slot is
    (1−j/B)^n ∼ exp(−j n/B).
For any fixed r distinct primes there, their p² divisibility events for one coefficient are disjoint, since p²q²>B. The joint missing probability is (1−rj/B)^n, asymptotic to exp(−rj n/B) because n/B²→0. Thus fixed falling factorial moments factor on any sublist of the tier with bounded expected number of failures.

The number of eligible primes up to u√B within tier j is asymptotic to (u−a_j)√B/log B for a_j<u≤b_j, by the prime number theorem in the fixed progression. The factor 1/2 from the progression cancels the factor 1/2 in log(√B). Hence at the tuned scale the expected failures in that part of the tier tend to (u−a_j)e^(−s); factorial moments give the Poisson law, jointly on finitely many disjoint sublists.

Earlier tiers have no failures with high probability whenever their j' satisfy j'λ>1/2: above B^(1/3), the floor count is at least the lower bound j' from the first earlier tier, and there are only O(√B) primes to test. At or below B^(1/3), the probability of valuation two for one coefficient is ≫p^(-2) uniformly (subtract the multiples of p³ and the floor errors), making their total missed-slot probability exponentially small. Conversely any fixed positive-width subinterval of a tier with j'λ<1/2 has diverging expected failures and probability of no failure tending to zero by the same joint count at order two. These observations prove the concentration and the atom in the theorem.

Finally in the first noncritical failed tier, take the first floor(z exp(j_*n/B)) eligible primes for fixed z≥0. This many fit in the tier because j_*λ<1/2. Their total missing count tends to Poisson(z) by the same fixed-order factorial moments, yielding the exponential law for K_B. This step uses the prime number theorem only to count the whole tier or a fixed-width portion; the final index scaling does not demand equidistribution of primes in a shrinking microscopic interval.

The result describes the finite coefficient sampling law, not representability by the positive integer cubic. It begins where Euler's floor correction becomes order log B rather than order one.
