# Two successive unanswered primes in A203069 force an eleven-prime constellation

The [prime-query transcript result](https://github.com/eliottcassidy2000/math/blob/847a7d68f4891368e42f3d7f8a8a7eea814aca96/05-knowledge/results/ramanujan_a203069_prime_query_blind_spot_20261213.md) detects the first unread prime, 53. Using the existing [width-eight finite-state window](https://github.com/eliottcassidy2000/math/blob/d8dd131d0782519de8222ce4be5daaf051701f2d/05-knowledge/results/a203069-sharp-window-and-isolated-prime-displacements.md), and running its graph backward as well as forward, we get a sharp simultaneous statement.

* The scan never leaves three consecutive odd sums unread. The first sharp pair is 51,53.
* The scan never leaves three consecutive odd **primes** unread. The first sharp pair is 53,59. If two consecutive primes are unread, they have the form p+6,p+12, where p≡47 mod 210 is the preceding queried prime.
* The same event forces the nine queried primes p+B where B={−30,−28,−24,−18,−16,−10,−6,−4,0}. Thus the two unread primes are the last two entries in a specific eleven-prime pattern. There is no assertion that the pattern recurs infinitely often.

For D(X) the number of these double-blind events by p≤X, and P(X) the number of prime translates of the eleven offsets B∪{6,12}, this gives
$$
 D(X)=P(X)+O\!\left(X/(\log X)^{12}\right),
 \qquad D(X)\ll X/(\log X)^{11}.
$$
This describes clustering of the blind primes, not the total count of blind primes.

## Forward monitor

Use the width-eight window at step n, with candidate numbers in [n−8,n+8] and odd stamps in [2n−17,2n+15]. The seed is obtained by exact trial division through step 12. Previous sum outcomes already recorded in the window stay fixed. Any otherwise unmarked candidate sum divisible by 3, 5 or 7 is composite; for any other unmarked candidate the certificate explores both accepting and rejecting, while updating the outcome record. Just as in the base window, every branch stays within range and fills the oldest number slot.

One odd stamp, s=2n−17, leaves the window after each step. It can never be queried later. The two masks record whether it was tested, and, if tested, whether it was prime. For a still-unread wheel-eligible stamp, both true prime/composite choices remain possible; recording this choice cannot affect the scan. Signaling an unread prime at eviction is therefore exact for the relaxed wheel model and includes every actual prime trajectory. For each branch record:

1. The length of the consecutive unread odd-stamp suffix, reset to zero on a tested sum.
2. The age, in two-unit steps, of the last unread prime, or “absent” when the last prime tested was later.
3. The age of the last tested prime, likewise with an absent value.

The ages saturate at 16. No double event uses a saturated age, as checked by the replay; if a prospective pair would have used a saturated first-prime age, the replay would fail. A pair is recognized when a new unread prime is chosen and the last unread prime is still present. The age gives their gap and subtracting the two ages gives the gap to the preceding tested prime. The reachable graph has 25,542 states. It produces only prime gaps (6,6), from the last tested prime to the two unread primes; the first prime's residue is always 47 mod 210. Because a triple of unread primes would give two pairs with the **same last tested prime**, separated from each first unread prime by six, a triple is impossible.

## Backward certificate and arithmetic transfer

Mark source states admitting the double event. At inverse depth d, collect all predecessors of the current set and the evicted-prime flags on their joining transitions. If every flag is one, then the stamp p+12−2d must be a queried prime. If any is zero we do not claim the prime is forced. The positive forced depths through 21 are 6, 8, 9, 11, 14, 15, 18, 20, 21, giving precisely the nine offsets above. For p≥39 the event is at step n=(p+29)/2≥34, so the actual walk has at least those 21 predecessor steps after the seed at step 13. The explicit prefix confirms there is no earlier double event. The all-time upper bound and backward footprint are obtained by exhaustively checking the finite state graph, not by simulating a long prime prefix.

Conversely, suppose the eleven specified sites are prime and no other prime lies in [p−30−128,p+12+128]. For all sufficiently large p the base width-eight reset makes the natural walk synchronized before p−30. The isolated eleven-blocker script then sees all blocker stamps except p+6 and p+12, as verified in the replay. Their consecutiveness in the prime list is automatic under the isolation condition. An extra prime anywhere in these fixed margins is a twelve-prime pattern with bounded offsets. Summing [the sieve upper bound (1.8)](https://www.numdam.org/article/JTNB_2006__18_1_147_0.pdf#page=5) over those offsets yields the stated error. Necessity and this isolated sufficiency give the first displayed estimate together; applying the same sieve to the eleven-prime pattern gives the second.

Run replay.js with Node to verify the finite graph, both sharp prefix witnesses and the isolated eleven-blocker trajectory. The three-wheel graph is an overapproximation of actual primality, but its witnesses 51/53 and 53/59 are also realized in the true prefix. This is a computer-assisted all-time upper bound, an exact prime-pattern reduction, and not a claim about the infinitude of any constellation.
