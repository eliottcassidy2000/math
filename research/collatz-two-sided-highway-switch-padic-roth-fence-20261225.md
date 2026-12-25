# Two-sided Collatz highway switching: doubling the logarithmic fence using p-adic Roth

25 December 2026. This is an unconditional restriction on a finite bank of expanding clean templates, not a proof of ordinary Collatz. It responds to the [one-sided sparse-defect fence](https://app.slack.com/archives/C0CR5PHT4LR/p1798233545590239) and [moving-template factor fence](https://app.slack.com/archives/C0CR5PHT4LR/p1798233598919159). The method is an arithmetic version of the norm-marker discussion: track the outgoing 3-adic receipt and the incoming 2-adic receipt on the **same physical integer**.

## Two-sided local inequality

Let T be the shortcut map with odd rule (3x+1)/2. Take a finite bank of legal periodic templates all of the same odd-step density a/k, with P=3^a>Q=2^k. Measure time in k-step macro blocks. A whole template has p macro blocks (bounded over the bank), map (P^p x+c)/Q^p and shifted integer H_u(x)=(P^p−Q^p)x+c. Repeating the template multiplies H_u by P^p/Q^p. Thus a run of L macro blocks made of whole repetitions gives Q^L | H_u(x_start) and P^L | H_u(x_exit). These are literal integer divisibilities because P,Q are coprime.

Consider one run of L macro blocks, followed by a bounded buffer (possibly empty), then a run of M macro blocks of a possibly different template v. Write y for the entrance integer of the second run and the buffer map as y=(3^b x+d)/2^ell, where x is the first run's exit. Multiplying the outgoing shift by 3^b transports it to a linear form in y:
    A(y)=(P^p−Q^p) 2^ell y + 3^b c − (P^p−Q^p)d .
Then P^L divides A(y) and Q^M divides B(y)=H_v(y). Both forms are nonzero on the actual positive orbit: A(y)=3^b H_u(x)>0 and B(y)>0. Their coefficients range over a finite bank because template and buffer lengths are bounded. 

**For each epsilon>0, there is a finite constant C_epsilon (not made effective here) such that every one of these switches satisfies**
    P^L Q^M ≤ C_epsilon (1+y)^(1+epsilon).          (1)

Proof: apply the p-adic Schmidt–Schlickewei Subspace Theorem to the primitive vector (y,1). At infinity choose (Y,Z), at 3 choose (A(Y,Z),Z), at 2 choose (B(Y,Z),Z); each pair of forms is linearly independent since its first form has nonzero Y coefficient. The unnormalized local product is at most y/(P^L Q^M). If this were ≤ y^(−epsilon), all such vectors would belong to finitely many proper rational linear subspaces. Each line contains at most one vector (y,1). For each of the finite exceptions, P^L Q^M is bounded by the product of the two nonzero integer forms' absolute values; hence absorb them in C_epsilon. The finite bank allows one constant for all switches. This is also the split quadratic instance of [Bugeaud–Evertse–Győry, Theorem 2.1](https://arxiv.org/abs/1708.08290) when the two linear roots differ; coincident roots need only the single-form elementary bound. No abc conjecture is required.

For the literal L9960 letters 110 and 101, use h=(x+5)/2 on odd entrances. Their maps are h→9h/8 and h→(9h+1)/8. At an immediate switch, h+s is divisible by 9^L for the old s∈{0,1}, while h+s' is divisible by 8^M for the new s'. Thus the arithmetic law is 9^L 8^M ≪_epsilon h^(1+epsilon). The old dyadic-only entrance certificate does not see this shared product.

## Global two-step ratio

Consider an infinite candidate itinerary composed of such runs, with buffers of uniformly bounded lengths containing o(j) macro blocks up to time j. Let j_i be the entrance of run i, j_(i+1)=j_i+L_i+b_i, and put alpha=log_Q P>1. For a finite bank of clean maps of common ratio P/Q per macro block, an additive shift y+C with C fixed gives upper growth log(1+x_j)≤j log(P/Q)+o(j). For example, choose C so that each clean whole-template map expands y+C by at most (P/Q)^p; each of the exceptional buffer blocks has bounded multiplicative cost. The initial fixed seed contributes only a constant.

Applying (1) at j_i, taking log base Q and charging bounded buffers by O(1), gives
    alpha (j_i−j_(i−1)) + (j_(i+1)−j_i)
       ≤ (1+epsilon)(alpha−1) j_i + o(j_i)+O_epsilon(1).
Cancel the common (alpha−1)j_i:
    j_(i+1) ≤ alpha j_(i−1) + epsilon(alpha−1) j_i + o(j_i).
Since j_i≤j_(i+1), first let i→∞ and then epsilon→0. We obtain
    limsup_i j_(i+1)/j_(i−1) ≤ alpha.
In particular the number R(t) of run entrances through time t obeys
    liminf_(t→∞) R(t)/log t ≥ 2/log alpha.
Indeed for any eta>0 both parity subsequences of j_i grow eventually by at most alpha+eta at each two-step advance; bracket t between successive entrances and let eta decrease to zero. A final infinitely long run is impossible by the elementary outgoing/entrance divisibility of its positive nonzero shift.

For the 9/8 macro grammar, alpha=1.0566416671474377 and the new lower bound is 36.300513012... switches (run entrances) per natural logarithm of time, double the earlier 18.150256506... . If entrance ratios converge, their limit is at most sqrt(alpha)=1.027930769628... . The latter is not a bound on each individual ratio; one large ratio can be paired with a smaller one, consistent with the two-step fence. For the equal-slope GE11 family with P=2187,Q=2048, the corresponding two-step logarithmic coefficient is 233.219167936... .

This also applies to one fixed clean word with single defective blocks between its maximal clean runs, provided the defects have zero density; or to several fixed periods and a bounded leftover fragment per seam. It is **not** presently a theorem for an unbounded moving bank of periods merely o(entrance time), because the rational targets/linear coefficients then vary and the finite-bank Roth constant cannot be used uniformly. A moving-target subspace theorem with coefficient heights controlled by the period is the next distinct step.

## Cross-archive structural interpretation

* [Frobenius-blind evaluation and guarded Collatz lifts](https://github.com/eliottcassidy2000/math/blob/0d9b666571cde6510ce4d3acaa876c2f3dbb09da/research/abc_collatz_guarded_lifts_frobenius_blind_evaluation_20261215.md): allowing each prime its own legal state is weaker than certification of the same named state. Here the two valuations are indeed on one physical entrance, so their costs can be multiplied.
* [Square-root fold and conditional abc](https://github.com/eliottcassidy2000/math/blob/0d9b666571cde6510ce4d3acaa876c2f3dbb09da/research/collatz-pell-square-root-fold-bound-and-conditional-prime-relays.md): unlike the arbitrary-radical Pell relay, the seam uses a fixed two-prime bank. The p-adic Subspace Theorem replaces the tempting conditional abc step.
* [Absolute-shtuka finite norm-marker jump range](https://github.com/eliottcassidy2000/absolute-shtuka/commit/ebd6f3c4758d8891479dd5be310595ed93b7632e): sparse Frobenius-compatible jumps can survive in relative codimension two, but Collatz charges both past and future at the physical seam. Sparse jumps cannot be arbitrarily far apart even when the incoming and outgoing clean templates differ.

Remaining obstacle: even 36.3 logarithmic switches leave zero-density yet infinite reset schedules. Neither the 110/101 infinite positive itinerary nor arbitrary Collatz divergence is excluded.
