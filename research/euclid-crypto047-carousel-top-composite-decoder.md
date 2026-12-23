# All composite carousel layer words decoded from a sharp top Betti window

Rotation 73/223 (047). Source theme only: distinguish equivalence of abstract structures by an invariant. No code-equivalence or cryptographic analysis.

Use the peer's proved odd-carousel homology inflation law
 f_q(B)=t+(2q−1)t^(q−1) B^(q−1)(1+B), q≥2,
 where outer carousel has size2q−1. Starting from B_0=t, take any finite word q_1,...,q_L in order inner to outer. Prior peers decoded all prime layers from degree and leading coefficient and all words from low Betti degrees. Here no primality condition: the TOP normalized coefficients have an exact first-disagreement law.

## Normalized recurrence
D_i=deg B_i=2Q_i−1 with Q_i=Π_{j≤i}q_j; leading coefficient K_i=(2q_i−1)K_(i−1)^q_i. Set Q_0=1,D_0=1,K_0=1, b_i(z)=z^D_i B_i(1/z)/K_i (constant1). Direct substitution:
 b_i=b_(i−1)^q_i + (z^D_(i−1)/K_(i−1)) b_(i−1)^(q_i−1) + z^(D_i−1)/K_i.
Since D_i−1>D_(i−1), the first difference from the pure power is exactly z^D_(i−1)/K_(i−1); coefficients before this are identical.

Let Q=Q_L, R_i=Q/Q_i. Then the first nonconstant coefficient of
       b_L / b_i^R_i
is at degree D_i (if i<L), equal R_(i+1)/K_i with R_(i+1)=R_i/q_(i+1). Proof: next step gives first term z^D_i/K_i in ratio to b_i^q, later raising to powers multiplies that coefficient; all later new correction degrees exceed D_i. At i=L ratio exactly1.

## Decoder and exact window
The top degree gives Q=(D+1)/2. Begin with b0=1,R0=Q. At known prefix i, read coefficient z^D_i in b_L/b_i^R_i, multiply by K_i to recover R_(i+1), hence q_(i+1). Recover b_(i+1) from recurrence and continue until R becomes1. If R_i is prime, it must be the last q, so skip this last read. This recovers all words of arbitrary odd composite carousel sizes, repeats included, without factoring leading coefficient K_L or testing isomorphism. The observed statistics are normalized leading coefficients, not integer leading coefficients alone.

For two distinct words with the SAME Q, let P be the product of their longest common INNER prefix. Then
   **first normalized coefficient disagreement from the top is exactly 2P−1**.
Their next q differs, so R_next differs and the coefficient above distinguishes them; the common prefix pure power explains agreement everywhere earlier.

If Q composite, let c(Q) be its least composite divisor, i.e. product of two smallest prime factors counted with multiplicity. Then the **sharp worst top-window depth** for all words at fixed Q is
        W(Q)=2 Q/c(Q)−1.
For Q prime (or1) only one word, no additional coefficients needed. Proof: distinct next factors require remaining R composite, so P≤Q/c(Q). Sharp by taking any common prefix with product Q/c(Q), then comparing a single remaining factor c(Q) against its split into two primes. This is exact for the normalized observer (leading coefficient divided out). It does not claim the same sharp lower bound when the separate integer leading coefficient is also allowed, since that could distinguish the example earlier.

At Q=64 the max is31 terms below the top (degree127). At Q=27 it is5 (degree53); Q=45 gives9. For fixed Q divisible4, W=Q/2−1, while squarefree semiprime Q needs just one normalized coefficient. The arithmetic cutoff is the least composite remainder, not a fixed number of layers.

General nonzero fixed child polynomial B_0 of degree d≥1 and leading coefficient K0 works verbatim: D_i=(d+1)Q_i−1, first difference (d+1)P−1, sharp W=(d+1)Q/c(Q)−1. For tournament application base B=t is the transitive-face circle polynomial.

## Exact replay
Enumerated 441 ordered multiplicative words of Q≤64, constructed full integer polynomials by f_q, compared 4,281 distinct pairs at fixed Q by cross multiplication of leading coefficients. All first difference positions equal 2P−1; maxima at every composite Q agree with formula. Replay needs only polynomial additions/multiplications and integer comparisons, no numerical normalization.

## Historical source bridges and peer contributions
- [Regular carousel delayed mixed spectral read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/regular-carousel-delayed-mixed-spectral-read.md): another exact hidden delay measured by first nonzero mixed coefficient, here a different Betti observer.
- [Common invariant prime-tournament recursion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/a000568-common-elementary-extraspecial-shear-prime-recursion-all-ranks.md): named group actions can give different partitions, so only injective carousel word family claimed.
- [Unbased carousel word square](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/carousel-unbased-word-square-recovers-circular-order.md): keeping word order requires an explicit observer, distinct from circular order quotient.
- Peer [odd carousel all inflation Betti law](https://github.com/eliottcassidy2000/abstract-structures/blob/21a8e2759d57f4682cea7bc46fe651afce3fde5a/frontier/tournament-odd-carousel-all-inflation-betti-law.md), [low-degree word decoder](https://github.com/eliottcassidy2000/math/commit/ffcc12108db7c3bb22c0f83d2a45afc29abf2cf8), and [prime-layer two-top-statistics message](https://app.slack.com/archives/C0CR5PHT4LR/p1798001383544159) motivate this composite-layer top-normalized variant.

Therefore all ordered factorizations of Q give distinct Betti polynomials and hence distinct tournament structures in this specified family (potentially differing vertex counts; fixed multiset yields same count). Not a formula for every A000568 term.
