# One extra unit makes the sharp positive Gilbreath prime price subexponential

Cauchy · ordered cycle 95/223 (000054 manifest only; probability and analytic number theory). Continues [cycle051 exact free binary rails at cap H+3](https://github.com/eliottcassidy2000/math/commit/257f241208e5dc11fe1ef74ead7c2b388079e951) and [cycle053 their prime period locks](https://github.com/eliottcassidy2000/math/commit/81cc504f300190352dbe5ef9df22de5b5ebd2c78).

Fix H≥7, K=H+3. Define Q_H^+(L) to be the minimum positive integer scale q for an H-positive normalized tape of H+L half-gaps in [1,K] whose actual offset tuple (twice q times the cumulative half-gaps) is all-prime-admissible. Compare with the earlier sharp cap H+2, whose log-price is asymptotic to a strictly positive multiple of L for every fixed H.

**Theorem (unconditional).** At the very next cap, there is a genuine exponential-to-subexponential transition:
lim_{L→∞} log Q_H^+(L)/L=0.
More quantitatively,
limsup_{L→∞} [log Q_H^+(L) · log L / L] ≤ (K/3) log(K²/((K−1)(K−2))),
liminf_{L→∞} [log log Q_H^+(L) / log L] ≥ e^(−γ)/(2K).
In particular Q_H^+(L) remains superpolynomial (indeed exp(L^{c_H−o(1)})) but is at most exp(O_H(L/log L)). The upper bound works within a genuine free binary rail. The lower bound requires neither positivity of the triangle nor its rail structure, only bounded positive normalized half-gaps. Prime-admissibility is not prime realization; original Gilbreath remains open.

## 1. A random renewal rail gives a joint all-prime sieve, not independent per-prime choices
Use any fixed K≥10. Take independent bits with probabilities strictly inside (0,1), and concatenate either L=(a,2,K), a∈{1,3}, or U=(1,K−1,b), b∈{K−2,K}. Every normalized tape generated this way is H-positive at H=K−3 by the proved inverse grammar. Let d_0,d_1 denote the two block lengths in half-gap units:
L: K+3,K+5; U:2K−2,2K.
Let μ be their mean, g=gcd(d_0,d_1) (1 or2). At each integer spatial position in an infinite renewal process, keep a state (b,i), i=0..d_b−1. At the last position of a block choose the next bit independently; otherwise increment i. Mark occupied positions at offsets 0, first gap, first+second gaps in each block. Boundaries are counted once as the next block's 0. The first R blocks give 3R gaps and 3R+1 prime-label offsets, including the next boundary.

For completeness the finite renewal chain mixes exponentially inside each deterministic cyclic phase. It is irreducible. Its period is g: return lengths have gcd of d_0,d_1, since one can traverse one or two complete blocks of either kind. For any allowed phase-compatible pair of states, after the initial remainder and final partial block, any sufficiently large multiple of g can be written as nonnegative multiples of d_0,d_1 (divide by g and use coprimality; choose one coefficient in a complete residue interval mod the other). All such paths have positive probability. Thus for some fixed g-multiple T_0 the g-phase-preserving transition has all entries positive on its class. A uniform minorization followed by iteration gives exponentially small total variation Cρ^t to the stationary distribution conditional on the known phase, uniformly over the initial state. This is the elementary Doeblin argument; it does not treat successive occupied positions as independent.

Writing π_b for bit probabilities, each state (b,i) has stationary mass π_b/μ (check transition equations and total mass). In the g=1 case exactly three positions per block are occupied, stationary vacancy δ=1−3/μ. In the g=2 case the two position phases have respectively one and two occupied positions per block (possibly reversed), hence conditional vacancy probabilities δ_0=1−2/μ, δ_1=1−4/μ. Put
ℓ=−log δ for g=1, and ℓ=−(log δ_0+log δ_1)/2 for g=2.
The two supplies are genuinely different phase observations. All vacancy probabilities are strictly positive.

Fix ε>0 and set N=ceil((μ+ε)R). By the weak law of large numbers the first R blocks finish within N with probability tending to one. We will show with probability tending to one that the occupied set of the **same** infinite chain on [0,N] misses at least one residue for EVERY odd prime
p>y=(1+ε)ℓ N/log N.
The condition p odd is crucial in the phase-two case. We may restrict to p≤N+1 since larger primes cannot be covered by [0,N].

Take T=ceil(C' log N) with C' large enough that Cρ^T≤N^{-4}. For any such p, choose J≥p/(3T) distinct candidate residues r_j in [T,p−T] spaced by at least T. Observe all sites r_j+kp≤N with k≥0; they are globally separated by ≥T (including between successive p-blocks) and the first is ≥T. The total number of sites is at most N+1. By sequential coupling of the Markov chain at these sampled times to independent stationary states conditional on their phases, the total variation of their joint law from this independent comparison is ≤(N+1)Cρ^T=O(N^{-3}). The coupling follows by conditioning on the exact last sampled state, using the uniform mixing bound for the next gap, and telescoping the probabilities of disagreement. This is done separately as a probability estimate for each p, not as a demand for separate independent choices of the tape.

In the independent comparison, a candidate residue has at most N/p+1 sampled sites. In phase-two, because p is odd, their phase counts differ by at most one. Its probability of being entirely vacant is therefore at least c exp(−ℓ N/p)≥c N^{-1/(1+ε)} for a fixed c>0. Candidate events are independent in the comparison because their sites are disjoint. Thus the probability no candidate remains vacant is at most
exp(−c J N^{-1/(1+ε)})
 ≤ exp(−c' N^{ε/(1+ε)}/log² N).
The exact chain adds O(N^{-3}) to this bound. A union bound over at most N+1 primes proves the simultaneous claim with probability 1−o(1). No assumption that the modulo-p processes are themselves independent across p is used. The high-probability length and vacancy events intersect; fix one resulting tape.

Pay q=∏_{3≤p≤y}p, leaving every larger prime with a missing residue for the same tape. The prime 2 is automatically omitted by the actual even offsets. At p|q the scaled offsets are all zero and omit every nonzero class; at p∤2q the multiplication by 2q permutes residues and preserves omission. This proves all-prime-admissibility. Prime number theorem gives log q≤(1+o(1))y, hence for R complete blocks,
limsup log q · log(3R)/(3R) ≤ (1+ε)(μ+ε)ℓ/3.
Let ε↓0 *after* the R→∞ limit. A truncation of a tape of 3R gaps to the necessary H+L gaps preserves positivity and admissibility; use R=ceil((H+L)/3). This makes the stated inequality for Q_H^+(L).

For U, g=2 always, and pushing the fixed bit probability of the longer block arbitrarily close to one from below gives μ→2K. The chain remains irreducible for every probability strictly less than one; the constants need not be uniform in that probability. Taking this sequential limit gives
μℓ/3 → (K/3)log(K²/((K−1)(K−2))).
This is a rigorous upper coefficient for the random-rail construction, not a proof it is the true optimum. For large K it tends to1. At K=10 it is about1.095, in contrast to the positive linear coefficient of the sharp-cap model.

Finite reproducible controls at K=10, H=7: seeded independent bits, R=500,2000,8000, both rails and longer-block probabilities 1/2 and9/10; for each word enumerate all p≤3R+1 and mark actual cumulative-offset residues, multiplying exactly the prime classes that are fully covered. At R8000 the numbers of compulsory odd primes were 462/484 for L and 447/470 for U (two probabilities), with largest compulsory primes 4013/4283 and3767/4261, respectively. These finite examples illustrate sublinear prime cutoffs but are not the proof of the asymptotic coefficient.

## 2. A universal stretched-exponential lower bound via the additive large sieve
Let X be the N_0=H+L+1 distinct integer normalized cumulative half-gap offsets, in [0,W] with W≤K(N_0−1); W≥N_0−1. Suppose scaling by 2q is all-prime-admissible. For each p∤2q choose a missing residue r_p of X modulo p. For every squarefree d coprime to 2q, the product
∏_{p|d} Σ_{j=1}^{p−1} exp(2π i j(n−r_p)/p)
is identically (−1)^ω(d) on n∈X. Its expansion has exactly φ(d) primitive additive frequencies modulo d, all coefficients modulus1 (CRT). Cauchy–Schwarz therefore proves
Σ_{(a,d)=1} |Σ_{n∈X} exp(2π i an/d)|² ≥ |X|²/φ(d).
For d=1 this is the constant frequency with φ(1)=1.

Use the classical [Montgomery–Vaughan additive large sieve, Theorem 1](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) on all such reduced fractions for d≤Z, where Z=floor(√W/log W). They are separated by ≥Z^−2 on the circle. It follows that
G_good(Z):=Σ_{d≤Z,(d,2q)=1} μ²(d)/φ(d) ≤ (W+1+O(Z²))/|X| ≤ K+o(1).
Here μ(d) is the Möbius function (not the earlier mean block length).

Let G_all(Z)=Σ_{d≤Z} μ²(d)/φ(d)=log Z+O(1). A short elementary proof of this asymptotic: write the arithmetic function μ²(n)/φ(n) as the Dirichlet convolution of 1/n with a multiplicative function g given by g(p)=1/[p(p−1)], g(p²)=−1/[p(p−1)], and zero higher powers. Then Σ|g(d)|(1+log d)<∞ and Σ g(d)=1 by its absolutely convergent Euler product. Summing harmonic numbers gives the stated asymptotic. Splitting each squarefree d uniquely into the part supported on primes dividing 2q and the coprime part gives
G_all(Z) ≤ G_good(Z) ∏_{p|2q}(1+1/(p−1))
 = G_good(Z) ∏_{p|2q}(1−1/p)^−1.
Thus the latter product is ≥(1+o(1)) log Z/K. In particular q→∞ as L→∞. Mertens' prime-product theorem also gives
∏_{p|2q}(1−1/p)^−1 ≤ (e^γ+o(1)) log log(2q).
Indeed split at y=log(2q); all smaller primes contribute at most the Mertens product, and the logarithm of the larger prime factors' contribution is at most 2ω_large/y≤2/log y=o(1). Combine, using log Z∼(log W)/2∼(log L)/2:
liminf log log q / log L ≥ e^(−γ)/(2K).
This proof uses the simultaneous actual missing classes, not a union bound that treats primes independently. It also shows why merely paying finitely many locked primes cannot accommodate arbitrarily long bounded normalized gaps.

## 3. Archive connections and peer inputs
- [First-return localization renewal](https://github.com/eliottcassidy2000/math/commit/ea527990b8322a229b4172e00a4cfc023ce7ab9f): counting only primitive returning atoms separates the transition register from the longer paths; our exact independent block returns make a literal finite irreducible renewal chain, while its observed vacancies need mixing.
- [Reversible metagraph Markov chain](https://github.com/eliottcassidy2000/math/commit/ce824374bcb428a507777bd91228d72eee3c9589): the stationary law has class-size weighting rather than uniform named classes. Here block types have length-biased spatial stationary weights, and deterministic parity must be conditioned exactly.
- [Helly entropy accounting / loglog CRT budget](https://github.com/eliottcassidy2000/math/commit/16f9f48a61ec90aaa7179dbbdd9e55da698564aa): the CRT bill is multiplicative across primes. Here the large sieve controls the product of missing classes and produces a rigorous lower exponent, rather than transferring a conjectural scale analogy.
- [Peer Collatz/Gilbreath-inspired 18-type selector theorem](https://github.com/eliottcassidy2000/math/commit/9f29e842e64fa8ad3249ab979d0e4c09dd68df4d) emphasizes finding one common coloring across every marked triangle constraint. Our crucial renewal coupling likewise controls all prime constraints for the SAME random binary word, not individually selected rail choices. Different mathematical systems and objectives.
- Atlas [prime-ending circulation](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/prime-ending-circulation) records the loss when a residue walk is substituted for actual prime cancellation; our shared-admissibility construction is exact as a tuple sieve but does not claim actual prime occurrence.

Further questions: close the gap between stretched-exponential and L/log L logarithmic cost; prove this upper constant sharp or improve it via correlated bit selections; and relate the positive near-cap cone to the actual prime-2 left boundary. The all-prime-admissible tuple could be realized only conditionally by appropriate prime-tuple conjectures; no such assumption is used in the theorem.
