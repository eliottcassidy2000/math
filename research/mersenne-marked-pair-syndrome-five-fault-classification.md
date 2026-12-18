# Five invisible faults on odd Mersenne clocks: an exact census

Let m≥5 be odd, N=2^m−1, and take five distinct named edges, each carrying a signed fault ±1. For the [two basic pair checks](./littlewood-mersenne-marked-pair-syndrome-and-three-faults.md) (endpoint XOR and (−2)^i layer sum mod N+2), the number of invisible signed patterns is exactly

    8Nm(3m−2).

This is for the two original checks only, not for the added positional checks. For example at 31 sites there are 16,120 patterns, and at 127 sites 135,128.

## A common cut for geometry and arithmetic

For a multiset of k exponents let S_t count the total unsigned length after rotating the exponents by t. Then the mean S_t is kN/m. For k=5 and m>5 there is a cut with S_t<N. For m=5 this still holds unless each exponent occurs once: if all S_t=N, the recurrence S_(t+1)=2S_t−N·(new wrapping multiplicity) forces every multiplicity to be 1. In that exceptional case the signed audit cannot vanish: the unsigned sum is the odd number N, strictly below N+2. Thus both the geometric closure modulo N and the signed audit modulo N+2 can be tested as ordinary integer equations at a common cut. An exponent rotation multiplies lengths by 2^t modulo N; for audit weights one absorbs wrap signs because 2^m≡−1 modulo N+2.

Endpoint XOR forces a simple pentagon: a simple graph with five distinct edges and even degrees cannot be a disjoint union of two smaller cycles, or have a degree-four vertex without at least two cycles.

An ordinary signed power-of-two relation with five terms either cancels a matched pair and leaves one carry, or is one of the two full binary split shapes:

* four equal powers summing to one power;
* three successive splits along one branch of a binary tree, giving lengths A,A,2A,4A against 8A.

To check completeness, the only other possible division of signs without a cancellation is three terms against two. If the two on the smaller side differ then the three on the other side must arise by splitting just one of those two powers, leaving a common term. If the two are equal then the three summing to their sum must contain that same power. Both contradict absence of cancellation.

## Counting physical supports and signs

* **Balanced tree:** four A steps against 4A. Anchor at the start of the four-step path. Each choice of repeated layer gives N supports and two global signings, for 2Nm.
* **Chain tree:** A,A,2A,4A against 8A. Four-step path has 12 orderings. Each gives N supports per repeated layer and two signings, for 24Nm.
* **One carry plus a matched pair B,−B, with B in neither A nor 2A layer:** anchor on the directed −2A edge, and order the remaining A,A,B,−B. Exactly six of the twelve orders do not put B and −B beside each other. That is the only way to repeat a vertex: a proper cancelling segment must have length two or its complement must. There are four fault signings (carry overall sign and matched pair sign independently), yielding 24Nm(m−2).
* **Matched pair in the 2A layer:** the only order up to orientation and cyclic rotation is A,2A,A,−2A,−2A. Indeed the positive 2A step cannot lie beside a negative 2A, so both neighbors are A. There are six fault signings from choosing the minority sign among the three equal-layer edges and reversing all signs. This gives 6Nm.
* **Matched pair in the A layer:** the minority A step must touch an opposite A step, because there is only one non-A edge, so the walk backtracks. No support.

The names A,B in this counting describe cyclic layers; choosing the common cut shows no additional algebraic signings appear when the chosen physical representatives wrap. In the tree cases support and anchor are recovered from the unique long edge and the directed short path. In the generic matched case the singleton layer is 2A and specifies the repeated carry layer A; the direction with the two A edges positive fixes the long-edge anchor. In the exceptional matched case that direction singles out the unique positive 2A edge. Consequently the support counts do not multiply-count rotations or converses.

An independent rooted-cycle enumeration for m=5,7,9,11 gives 5,200, 10,640, 18,000, 27,280 oriented signed cycles through a fixed root; multiply by N/10 to obtain the named counts.
