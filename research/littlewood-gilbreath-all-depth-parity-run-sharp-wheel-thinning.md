# Sharp all-depth Gilbreath parity-run scale in weakly predictable tapes

2026-12-23. The user asked for uniform estimates excluding long parity runs and for the evidence needed to justify prime-sign independence. The peer [mod-30 thinning crossover](https://github.com/eliottcassidy2000/math/commit/33bdbe217f2596e466b617247757be089889e847) gives a finite-phase null model. Here the all-depth run threshold is twice the single-row logarithmic scale, with a proof that needs only a precise conditional predictability bound rather than independence of all overlapping triangles.

## Theorem (conditional statistical input)

Let b_0,...,b_(N-1) be a random binary tape. Assume that, for every index and every positive-probability past, each bit has conditional probability between 1/2-epsilon_N and 1/2+epsilon_N, with epsilon_N -> 0. One may condition on any initial external history for which this same bound holds. Let D b_i=b_i+b_(i+1) mod 2. Over ALL difference rows D^r b contained in the tape (r>=1), let L_N be the length of the longest constant run.

Then
    L_N/log_2 N -> 2 in probability.
This holds in particular for the fair iid tape, and for independent weak thinning of the actual mod-30 candidate wheel at any retention p_N -> 0. There is no independence assumption on the derived row cells; their overlaps are accounted for exactly.

More generally over F_q, if every conditional symbol probability is 1/q+o(1) uniformly and D is the signed forward difference, the analogous longest constant run over its entire triangle satisfies L_N/log_q N -> 2. In odd characteristic this is a signed-linear result, not a statement about iterated absolute differences modulo q.

### 1. Conditional law of a linear constraint system

For any consistent affine linear system on tape positions of rank k over F_q, eliminate equations using their distinct rightmost pivot positions. Reveal symbols in increasing order. At each pivot exactly one symbol is required by already revealed positions; nonpivot positions are unrestricted. With alpha<=conditional symbol probability<=beta, the probability of satisfying the system is between alpha^k and beta^k. This also holds conditionally on any fixed prior history, if the system uses only positions after that history. No joint distribution of comparisons or gates is assumed.

In particular an L-cell run in a fixed row has rank L: successive constraints have increasing rightmost indices and coefficient 1 (or -1). Thus a union bound over at most N²/deterministic possible row/window choices, and q possible constant values, gives
    P(L_N>=L) <= q N² beta^L.
Here N² is merely the number of available starting/depth pairs, not the number of independent events. Set L=ceil((2+eta) log_q N), obtaining probability N^(-eta+o(1)) ->0. Restricting to any fixed row gives the single-row coefficient 1; to powers-of-two rows only gives an upper cutoff (1+eta)log_q N since there are O(N log N) starts.

### 2. Exact intersection rank of translated Pascal cones

Represent linear forms by polynomials in X, the coefficient at X^j recording the j-th symbol. Window start i in row r gives constraint span
    V_(i,r) = X^i (X-1)^r * F_q[X]_(degree<L).
In characteristic two X-1=X+1, the Rule 90 Pascal mask. Since X and X-1 are coprime, the intersection of two such spans consists of multiples of their lcm with degree at most the smaller of the two original maximum degrees. Its dimension is exactly
    max(0, L+min(i+r,j+s)-max(i,j)-max(r,s)).
In particular if either |i-j|>=L or |r-s|>=L, the intersection is zero. In a fair iid input the corresponding constant-run indicators are pairwise independent, regardless of how many raw input cells their cones overlap. In a conditionally near-fair tape the combined system still has rank 2L, so its probability is at most beta^(2L).

### 3. Lower bound at all depths with no exact independence assumption

Fix eta in (0,1), set L=floor((2-eta) log_q N), and divide the tape into consecutive chunks of length B=floor(N^(1-eta/4)). Within each chunk select starts i and depths r on a grid of spacing L, both in [L,B/3], so every selected window fits in the chunk. There are m asymptotic to B²/(9L²) windows. Count just all-zero runs, and call the number X. Distinct windows have intersection rank zero as above.

Conditioning on the history preceding the chunk, E X>=m alpha^L, and E X²<=m beta^L + m(m-1) beta^(2L). As epsilon_N ->0, alpha^L=q^(-L) N^(o(1)), beta^L=q^(-L) N^(o(1)). (The notation permits either sign in the o(1) exponent.) The first term divided by (m alpha^L)^2 is N^(-eta/2+o(1)), and the second ratio is at most (beta/alpha)^(2L)=N^o(1). Cauchy--Schwarz therefore gives conditional probability of at least one run >=N^(-o(1)), uniformly in the past. There are asymptotically N^(eta/4) disjoint chunks. Multiply the conditional failure bounds sequentially; probability all fail tends to zero. This proves the lower threshold. If epsilon_N log N is bounded, the conditional chunk success lower bound can even be taken to be a positive constant.

## 4. The actual mod-30 candidate wheel, thinned independently

To read both the mod-30 candidate wheel and the modulo-four bit, retain the sixteen residues coprime to 30 modulo 60:
    (1,7,11,13,17,19,23,29,31,37,41,43,47,49,53,59).
For sign +1 meaning residue 1 mod4, their tape is
    (+,-,-,+,+,-,-,+,-,+,+,-,-,+,+,-).
Retain each candidate independently at rate p, x=1-p. Conditional on the preceding retained phase i, the next phase makes k steps with probability p x^(k-1)/(1-x^16), k=1,...,16. The sign tape satisfies s_(i+8)=-s_i. Therefore its conditional mean is
    p/(1+x^8) sum_(k=1)^8 x^(k-1) s_(i+k).
The conditional absolute mean maximum (over i) is attained from phase 17 or 47 and equals
    p [1+x-x²+x³-x⁴-x⁵+x⁶+x⁷]/(1+x^8).
To verify the maximum, compare the eight phase polynomials and their negatives (the other eight phases negate them). The displayed coefficient vector dominates the others by prefix sums, except the negative polynomial at phase 1 whose difference is 2x³(1-x)(1-x²)>=0. This is a finite polynomial inequality on x in [0,1]. Hence conditional bit probabilities belong exactly to [1-beta,beta] where
    beta = 1/2 + p[1+x-x²+x³-x⁴-x⁵+x⁶+x⁷]/[2(1+x^8)]
         = 1/2+p/2+O(p²).
Conditional on only the observed signs, rather than the entire hidden phase history, the same interval bounds hold by averaging. Thus p_N ->0 suffices for the sharp all-depth threshold, uniformly even if p_N log N diverges.

For odd retained candidates P_j, define b_j=(P_j-1)/2 mod2. The half-gap row has parity D b. Every iterated absolute difference, after normalizing by two, has parity given by the next D power because subtraction and absolute value agree mod two. Therefore the theorem applies exactly to the parity shadows of the thinned candidate gap triangle.

## 5. What actual prime evidence would suffice, and what would not

The transition law above is only a null model. A sufficient statistical transfer would be a family of randomized actual-prime windows with uniform, past-conditional mod4 predictability 1/2+o(1), OR suitable uniform rank-system probability bounds for just these one- and two-cone families and a lower survival bound after chunk conditioning. Marginal equidistribution and all fixed-length pattern frequencies alone do not imply such a bound. Nor does a Cramér-scale maximum gap bound. The lower result here tells us that log_2 N is the wrong all-depth cutoff even under independent signs; 2 log_2 N is the right leading coefficient of this null model.

The corresponding F_q proof applies to SIGNED difference masks modulo odd primes, but absolute difference comparisons insert sign gates. Nor are actual prime residues mod q uniformly distributed over all of F_q (zero excluded beyond q itself). Thus this does not settle the requested uniform divisibility-run bounds, and the leading Gilbreath wall remains a nonlinear arithmetic problem.

## Archive bridges

* [Ternary even-cone Rule90 lift](https://github.com/eliottcassidy2000/math/blob/77f6dff43fa1ca0f4401768236e3bbf56cf33226/research/gauss-gilbreath-ternary-rule90-even-cone-law.md) already separates parity from high-bit annihilation; the two-cone polynomial rank here counts their overlap without treating them as independent raw rectangles.
* [Gilbreath peak retag mod2 gadget](https://github.com/eliottcassidy2000/math/blob/77f6dff43fa1ca0f4401768236e3bbf56cf33226/research/gilbreath-peak-retag-mod2-gadget-and-one-parity-weights.md): polynomial pivot evidence survives any hidden comparison signs in characteristic two only.
* [Terminal parity spread](https://github.com/eliottcassidy2000/math/blob/77f6dff43fa1ca0f4401768236e3bbf56cf33226/research/gilbreath-terminal-parity-spread.md): marked rank and terminal position differ; the lcm calculation quantifies interference between two depths and two starts.
* The peer [mod-30 thinning cut crossover](https://github.com/eliottcassidy2000/math/commit/33bdbe217f2596e466b617247757be089889e847) uses the eight-phase ending tape to compare directed cuts. Our new sixteen-phase refinement tracks parity modulo4 and gives a uniform conditional bound, rather than assuming independent prime endings.

Null model/conditional theorem only. No actual-prime proof or Gilbreath proof follows.
