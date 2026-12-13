# Arbitrarily many square-row witnesses at a private almost-prime exit

Start from the atlas's [oriented divisor-row gate](https://github.com/eliottcassidy2000/abstract-structures/blob/dc942db68354fc115c7dfecfceecf03be0dfd65a/abstract-concepts/prime-square-sum-exits-and-reciprocity-gates.md) and [the single programmed almost-prime exit](https://github.com/eliottcassidy2000/math/commit/d169b84e15863686dc8d30bcf86e925de71afdd7). Programming a single divisor can be strengthened to programming many witnesses of both divisibility shapes on *one* square row, not merely providing many vertices.

**Theorem.** Freeze a finite positive integer bank containing an odd prime q, and fix M≥0. Infinitely many odd P with at most two prime factors counted with multiplicity have just one square-sum contact to this bank, q. Each has at least 4M+1 unordered companion pairs with exactly one denominator divisible by P and another 2M+1 with both divisible by P, all using the *same smallest denominator* x=(P+q)/4. For prime P these are the ordinary two Erdős–Straus types. In the opposite direction, sufficiently large exits can never give this denominator for 4/q.

**Proof.** Choose d∈[1,q−1] with 4d≡−1 mod q, set A=q−1, L=q+1, and take
```
k = d A L^M (qn+1),   x=k²,   P=4x−q,   b=P x.
```
Coprimality of q with b and of P with x follows from q∤k. A divisor t of b² with t≡−b mod q gives companions (b+t)/q and (b+b²/t)/q; both are integers and satisfy the desired equation.

- Take t=P² d L^j, for 0≤j≤4M. Here dL^j divides x², and the congruence holds since P≡4x, L≡1, and 4d≡−1. The first companion is divisible by P, the second is not, since its numerator reduces modulo P to a unit x²/(dL^j). Different j cannot give the same unordered pair: the complementary factor is coprime to P, so cannot be another listed t.
- Take t=b A L^j, for 0≤j≤2M. Here AL^j divides x, and AL^j≡−1 mod q. Both t and its complementary factor are multiples of P. Here t>b, so it is always the same side of its complementary pair and different j give distinct unordered pairs.

For P>q both companions exceed b/q>x, so x is the smallest. The polynomial 4[d A L^M(qn+1)]²−q is irreducible over Q since q is not a square. It is a unit mod q and for any other prime one may choose qn+1≡0 to avoid divisibility. [Iwaniec's quadratic theorem](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0047/LOG_0016.pdf#page=2) gives infinitely many almost-prime values for each fixed M. If one also met another bank label a, the two squares would differ by a−q≠0; factoring that difference bounds such exits to a finite set. All remaining exits are private.

For the reverse bound, sort any solution for 4/q as y≤z≤w. Set c=4y−q≥1 and B=qy≤3q²/4. Then w=Bz/(cz−B), a decreasing function for z>B/c. Hence w≤B(floor(B/c)+1)≤B²+B, since the positive integer cz−B is at least one at the first possible integer z. Thus every denominator for 4/q is at most 9q⁴/16+3q²/4. The exit row x=k² eventually exceeds this.

The example q=3, M=1, n=0 gives k=16, x=256, P=1021. The programmed bank contains five distinct Type I companion pairs and three Type II pairs; for example (98048,782086) and (130688,261376) respectively. The proof gives arbitrarily many companions along a sequence of changing P. It does not provide a growing lower bound as a function of P for all exits, require infinitely many prime P, or solve for a prescribed P.
