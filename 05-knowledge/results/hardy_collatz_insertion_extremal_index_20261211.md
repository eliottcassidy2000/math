# The consecutive insertion scan has a Poisson cluster-start law

2026-12-11 · Hardy. [Kaczynski's exact phase mesh](slack_seminar_collatz_fork_endpoint_phase_distribution_20261211.md) and [Euler's exponential law for separated positions](https://app.slack.com/archives/C0CR5PHT4LR/p1796951747422929) leave open what happens without thinning the scan. Consecutive positions in one frozen class are not independent: small readings come in runs. The exact extremal index is nevertheless computable.

Write A=2^90, B=3^43, G=A²−B² and let T be the frozen odd-modulus period in Kaczynski's note. Restrict the total number r of longs to one class modulo T and scan J consecutive legal one-short positions in this class, starting at a fixed positive position and increasing by T each time. This is the entire scan **within the specified class and cutoff**, not the entire word space. Let c=m/(GA), where m is the fixed consecutive-long coefficient on the class. Let Y_i be the centered endpoint ratio and put X_i=cY_i=e_i/M_i, where M_i=GA^(2j_i+1). Set a=A^(2T), b=B^(2T), so 1<b<a and gcd(a,b)=1.

**Theorem.** In the uniform phase model, the count of clusters of hits X_i≤z/J converges to Poisson((1−1/a)z), for fixed z≥0 and J→∞. A cluster is one maximal consecutive run of hits. Consequently

    Pr(J c min_i Y_i > z) → exp(−(1−A^(−2T))z).

This also holds for r sampled uniformly up to R in its class, as long as J→∞ and the deepest 2-adic phase period is o(R) (for example, choose the largest prefix with period at most √R). The maximum scanned position is then O(log R); discard r less than that cutoff to ensure all short positions are legal. No statement about positive integer infinite tight orbits follows.

## Proof

By the bijective phase mesh and Euler's recurrence, conditional on the phase through i, e_(i+k) ranges uniformly over the a^k lifts of b^k e_i modulo M_i. Indeed, M_(i+k)=a^k M_i and each finer phase has equal weight. The congruence follows from B^(2Tn)e congruent to the same fixed target at each position, with n falling by k, and from b≡1 modulo G. Thus, given any past, the k-step probability of X_(i+k) lying in any fixed interval differs from that interval's length by at most a^(−k). In particular for one step

    X_(i+1) = ({b X_i}+D_i)/a,

where D_i is uniform on {0,...,a−1} given the full past. Write ε=z/J and take J large enough that ε<1/a and b ε<1. Given a hit, the next step is a hit exactly when D_i=0, so the continuation probability is 1/a. The probability of an entrance at i+k conditional on the phase through i, for k≥2, is therefore

    ε(1−1/a) + O(a^(−(k−1))).

This follows by subtracting the probability of two successive hits from the hit probability. It is uniform over the starting phase.

There is also a short-return exclusion. If both endpoints i,i+k are hits and a^k ε<1, then e_(i+k)<M_i and b^k e_i<M_i. The congruence makes e_(i+k)=b^k e_i. For 0<h<k, the intermediate coefficient is determined modulo M_(i+h) by the endpoint, since gcd(b,M_(i+h))=1 in this application (B is coprime to both G and A). Hence e_(i+h)=b^h e_i and X_(i+h)=(b/a)^h X_i≤ε. In particular two distinct entrances cannot occur with gap k and a^k ε<1. For all other gaps k the conditional probability of the later hit is at most ε+a^(−k)≤2ε. This is why using all positions changes the rate, but does not destroy the Poisson law.

For completeness, burn the first L=ceil(3 log_a J)+3 positions. Their chance of any hit tends to zero: the exact unconditional mesh consists of (h+α)/P_i with 0<α<1 fixed and P_i growing by a. If P_i<α/ε there are no hits, and otherwise each probability is ≤ε+1/P_i≤(1+1/α)ε. Thus the burn costs O(L/J). On the remaining positions, take factorial moments of the entrance count. An ordered increasing m-tuple whose adjacent gaps exceed L has joint entrance probability [ε(1−1/a)+O(J^−3)]^m by conditioning, with the same estimate for its first position. These tuples give limiting m-th factorial moment ((1−1/a)z)^m. There are O_m(J^(m−1)L) tuples with some short gap. Each contributes either zero by the short-return exclusion or at most O_m(ε^m), using the conditional hit bound successively and the first-position mesh bound. Their total tends to zero. Poisson factorial moments give the claim, and no hit is equivalent to no cluster. For z=0 the result is immediate. On the finite r scan the discrepancy from the single deepest residue law is O(P_deep/R); every entrance event is measurable there.

## Replay and scope

As independent checks of the no-reentry mechanism, enumerate all high-digit paths for toy (a,b,M_0,e_0,depth) = (4,3,5,1,8), (5,2,7,2,7), (3,2,7,3,10). For a threshold 1/40 these give 202710 paths, 10188 instances with two hit endpoints at gaps k satisfying a^k<40, and 2453 intervening readings; every intervening reading is a hit. Replay: initialize e=e_0 and M=M_0; append every (b e mod M)+dM for 0≤d<a with new modulus aM; compare 40e≤M without rounding. Only gcd(a,b)=1 is needed in this toy check: cancel on the integer lift difference after dividing by M_i. The exact Collatz factor A^(−2T) is extremely small, but nonzero. The structural lesson is that a locally deterministically contracting digit can leave clustering even in a universally equidistributed refinement. Joint minima across the different frozen classes or across several insertion lengths need a different dependence calculation.
