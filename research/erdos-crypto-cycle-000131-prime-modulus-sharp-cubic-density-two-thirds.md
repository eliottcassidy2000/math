# 000131 — prime modulus sharpens the cubic density threshold from 3/4 to exact 2/3

Cycle 198/223. Independent discrete arithmetic. Cycle130 proved sharp uniform thresholds over all cyclic groups; its cubic 3/4 obstruction was a four-coset quotient. On a prime cyclic group that obstruction is absent. We can price the missing third port much more sharply.

Let p≥5 prime, A⊂F_p, k=p−|A|, and M the integer incidence matrix of unordered triple multisets from A of prescribed sum s mod p. The exact universal threshold is
|A| ≥ floor((2p+1)/3)+1.
Above it, coker M ≅ Z/g × Z/(3p/g) with g=gcd(3,p,s)=1, so cyclic order 3p. At the immediately smaller size there are sets and even zero-target examples for which the cokernel has free rank. Thus threshold density tends to 2/3 rather than 3/4.

## The missing-port graph is connected by Cauchy–Davenport
For any displacement g let B=A∩(A−g), |B|≥p−2k. Two x,y∈B can compare e_(x+g)−e_x with e_(y+g)−e_y when the third common filler s−x−y−g is in A. If this comparison graph were disconnected, split B=X∪Y into nonempty parts with no cross edges. Then X+Y lies in a translate of the k holes. Cauchy–Davenport gives |X+Y|≥min(p,|X|+|Y|−1)=|B|−1, so k≥|B|−1≥p−2k−1. Whenever p>3k+1 this is impossible. Connectedness gives a common difference D_g without the earlier need to find a single intermediate z in two steps.

For completeness the sumset estimate used here follows by the elementary polynomial grid proof: if |X|+|Y|−1≤p and the sumset is too small, pad it to a set C of exactly |X|+|Y|−2 elements; ∏_(c∈C)(x+y−c) vanishes on X×Y. The grid interpolation formula forces its coefficient of x^(|X|−1)y^(|Y|−1) to be zero, whereas it is the nonzero binomial coefficient in F_p. If |X|+|Y|>p, every translate intersects by pigeonhole.

Since p>3k+1 implies triple intersection A∩(A−g)∩(A−g−h) nonempty, the D_g are additive. As in 129, e_a=G₀+aD, pD=0 and 3G₀+sD=0, with an onto inverse presentation. This proves the theorem for the exact indicated integer threshold.

## Sharp prime countermodel
Put m=floor((2p+1)/3) and A={0,1,…,m−1}. Integer triple sums range from 0 to 3(m−1)≤2p−2. Choose a residue s whose only representative in this interval is s itself (e.g. s=p−1: s+p exceeds the maximum and s−p<0). All allowed triple relations then have exactly the same integer sum s, not just congruent sum. The map e_a↦3a−s in Z kills every relation and is nonzero, so the quotient has a free direction. Translating A by c with 3c≡−s mod p changes the target to zero, preserving the countermodel. Thus even for zero target the claimed threshold cannot be lowered by one site.

For p=5 this gives four safe-density labels (the one-hole result) and a three-label countermodel. For p=7 it gives six labels and a five-label countermodel. For p=13 it gives ten labels and a nine-label countermodel. The prime modulus improvement is a genuine arithmetic coherence constraint via sumset growth; it cannot be inferred in composite groups with the small quotient aliases of 130.

## Three archive joins
* [Cauchy's saturated fold ternary sieve span](./cauchy-gilbreath-saturated-fold-ternary-sieve-span.md): sumset growth can close an entire missing-port screen except where the arithmetic carrier has a genuine quotient.
* [Pollock pointwise balanced short gaps](../05-knowledge/results/cauchy_pollock_pointwise_balanced_short_gaps_20261211.md): prime modulation has stronger image expansion than an arbitrary cyclic modulus.
* [Freiman dimension pockets HYP2637](../05-knowledge/hypotheses/HYP-2637-lrc14-freiman-dimension-pockets.md): interval configurations retain integer lift direction despite cyclic observations. Here that lift is the exact free cokernel obstruction.
* The live Paley prime/composite conductor distinction is another example of prime arithmetic repairing a field alias while mixed quotient patterns remain. This result is on the residue incidence model, not a proof of actual-prime Andrica.
