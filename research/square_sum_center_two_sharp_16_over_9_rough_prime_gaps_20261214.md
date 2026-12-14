# Sharp height for induced square-sum subdivided stars centered at 2

Let H(r) be the least maximum label of an induced subdivided r-star in the graph on positive integers with adjacency when the sum is a square, with center label 2. Then
```
H(r) = (16/9 + o(1)) r² .
```
[Littlewood's port-matching argument](https://github.com/eliottcassidy2000/math/blob/bf9ae324b839495ea8a81b4aef507226d13277d4/research/square_sum_center_two_odd_even_sum_2469_and_port_matching.md) gives the lower bound and a 2.469 upper bound using finite menus in a fixed number of bands. Here we fill all but an arbitrarily small fraction of the port-only optimum by changing the gap selection. This settles the leading constant for this specific induced family, not general square-sum graph realization.

## Rough prime gaps on almost every index

**Lemma.** Fix C>2 and η>0. There is an arbitrarily large integer B such that the integers t admitting a prime q∈[B,2B] with no prime factor ≤CB in 2t+q have natural density at least 1−η in each parity class. All parameters are fixed before taking the density; this does not assert the existence of such q at every t.

**Proof.** Fix a large L≥3 and put Q=∏_(p≤L) p. Condition on each t≡b mod Q. For every p≤L choose a nonzero residue avoiding −2b mod p: at p=2 the odd residue works, at p≥3 at most one of at least two units is excluded. CRT gives a single unit residue a mod Q suitable for that b. Let A be the primes q∈[B,2B] in that residue. By the prime number theorem for fixed progressions, N=|A| ∼ B/(φ(Q)log B). We use B≫Q and write Z=CB.

The remaining tests, for L<p≤Z, are independent uniform residue coordinates of t by CRT, conditional on b. For one q the passing probability is P=∏_(L<p≤Z)(1−1/p), independent of q. Even the product over all odd integers from 3 to Z is ≫Z^(−1/2), so NP tends to infinity with B for fixed L,C. For two distinct q,q′, their joint passing probability divided by P² is at most
```
∏_(p|q−q′, p>L) (1 + 1/(p−1))
  = ∑_(d|q−q′, d squarefree, all p|d greater than L) 1/φ(d).
```
A shared forbidden residue multiplies the ratio by p/(p−1); distinct forbidden residues give a factor less than 1. Extending the displayed prime product beyond Z only helps the bound.

Average this over ordered distinct q,q′, using N² as the denominator. For 1<d≤√B, each q′ is in the single unit class q mod Qd. [Montgomery–Vaughan's Brun–Titchmarsh bound](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) in an interval of length B is at most 2B/(φ(Qd)log(B/(Qd))). For every fixed Q, as B→∞ the proportion among A is thus O(1/φ(d)), with absolute constant. The summed contribution is
```
O( ∏_(p>L) (1 + 1/(p−1)²) − 1 ) = O(1/L).
```
The contribution of d>√B is o(1) uniformly in the distinct pair: 1/φ(d)≪d^(−1/2) and τ(|q−q′|)≪B^(1/8), giving O(B^(−1/8)). The elementary totient bound follows prime by prime from φ(d)≥√(d/2); the divisor bound uses the usual τ(n)≪_ε n^ε. Thus the second moment of the number of passing q, normalized by (NP)², is at most 1+O(1/L)+o(1), including the diagonal 1/(NP). The second-moment inequality bounds the fraction with no passing q by O(1/L)+o(1). Choose L first, then B large enough for all finitely many b. Parity is already a coordinate of b. This proves the lemma using only a finite wheel for each claimed density.

## A passing prime gives a private leaf without bands

Fix δ∈(0,1/2), take C=4/δ, and choose B from the lemma with B>C and Bδ>1. Work in one parity with δM≤t≤M and use passing q(t) only. For M sufficiently large define the normalized port and leaf by
```
P_t=t²−2,   L_t=q(2t+q)+2 .
```
If the leaf hits a retained port w, then q(2t+q)=g(2w+g), where g>0 is the gap between the new square root and w. Since q≤2B and M≥2B, we have g≤q(2M+q)/(2δM)≤4B/δ. Every prime dividing g is therefore q: 2t+q has no factor at or below CB. There are only two options, 1 and q, since q²>CB. The option 1 gives w=(q(2t+q)−1)/2 >M, because qδ>1. The option q forces w=t.

Different q's give distinct leaf labels: the prime q≤2B divides its own product but does not divide the product for any different passing q′. For the same q the label strictly increases in t. All leaves have O_(B)(M) height. The sieve has replaced the affine repair-target bookkeeping entirely. In atlas terms, the [named-port warning](https://github.com/eliottcassidy2000/abstract-structures/blob/92f193a9ad46a9131b888dec931c6b2e8a02f802/abstract-concepts/erased-strongly-regular-neighborhoods-petersen-switch.md) is handled by a prime mark that kills every competing contact gap, not by counting acceptable residue labels without checking incidence.

## Join the two charts at the center

Use odd t with cutoff M and even t with cutoff floor(M/2), with the same δ, B and guard relative to each local cutoff. Give the even chart labels 4t²−2 and 4q(2t+q)+2, as in Littlewood's construction. Its port–leaf sum is four times the normalized sum, so the private-leaf proof transfers exactly.

Odd ports are 7 mod 8, odd-chart leaves 1 mod 4; even-chart ports and leaves are 14 and 6 mod 16. In the odd chart, port–port, leaf–leaf and center–leaf sums are nonsquares (respectively 6 mod 8, 2 mod 4, 3 mod 4). In the even chart those sums are respectively 12 mod 16, 12 mod 16 and 8 mod 16. For any mixed pair with odd-chart port the sum is 5 mod 8; for any mixed pair with odd-chart leaf it is 3 mod 4. Labels cannot coincide across the blocks or across the two types inside a block. Both sets of ports meet center 2, with no other edges.

The resulting arm count is at least (3/4)(1−δ)(1−η)M−O_(B,C)(1): the passing property is periodic, with density ≥1−η in each parity, so the same density applies on any long interval. For large M the maximum label is at most M². For every fixed δ,η take M large enough to supply r arms and delete excess whole arms. Then let δ,η tend to zero to get limsup H(r)/r²≤16/9. The port matching gives the opposite liminf. There is no assumption about simultaneous primes of the form 2t+q: those numbers need only avoid the fixed CRT set of small primes.

## Quantitative refinement

In the above scheme set B=floor(sqrt(log M)), L=floor(log log B), and δ=1/L for large M. The primorial Q=exp(O(L)) is polylogarithmic in B. The [Siegel–Walfisz prime number theorem in small progressions](https://annals.math.princeton.edu/wp-content/uploads/annals-v161-n3-p11.pdf#page=7) now makes N∼B/(φ(Q)log B) uniform in the classes a chosen for all t≡b mod Q. The preceding Brun–Titchmarsh ratio is uniform for d≤√B because Qd≤B^(2/3) eventually. With Z=4BL, the diagonal contribution is O(φ(Q) log B sqrt(Z)/B)=o(1/L), and the large divisor contribution is O(B^(−1/8)). Thus the conditional failed fraction is O(1/L) uniformly in b. The whole test is periodic modulo the primorial through Z, which is exp(O(BL))=M^o(1). Its discrepancy on each chart interval is at most one period and hence o(M/L). The larger gap menu still gives leaf labels O(BM)=o(M²).

In particular the constructed arm count is (3/4)M−O(M/log log log M). Taking M=(4/3)r+O(r/log log log r) with a sufficiently large positive constant, and combining with the matching lower bound, gives
```
H(r) = (16/9)r² + O(r² / log log log r).
```
The implied constants need not be effective in this refinement, and the statement is asymptotic. [Independent sharp leading constant and incidence check](https://github.com/eliottcassidy2000/math/blob/ea90b44964f5357d20b2ae6ea984e641c7689211/research/square_sum_center_two_subdivided_star_sharp_16_over_9_erdos_20261214.md).

For an exact modest-size incidence check (not a test of the asymptotic error), choosing B=101, δ=1/5 and both normalized charts as above produced 43, 584 and 2,077 arms at M=1000,2000,4000 respectively. All 9,316,372 unordered vertex pairs across the three constructions matched the exact induced adjacency conditions. The small instances may have many failed guards; no high-density finite bound is inferred from them.
