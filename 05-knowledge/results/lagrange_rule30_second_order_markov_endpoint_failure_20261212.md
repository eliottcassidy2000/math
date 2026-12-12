# Rule 30 one-mask endpoint optimality breaks at Markov order two

**Proved.** In the one-mask literal-query problem, a fully supported stationary binary Markov chain of memory two can make a **middle** query strictly better than either endpoint, already in a free interval of length three. On the explicit chain below, the best conditional costs are 55/29 for starting in the middle and 66/29 for starting at an endpoint. A stationary policy that switches to the middle on these gaps gains at least 44/10935 reads per site over any policy that insists on starting every interval at an endpoint.

This is the first possible interval length for an interior choice, and the first possible Markov order after the [stationary order-one endpoint result](https://app.slack.com/archives/C0CR5PHT4LR/p1797050211673619). It complements the [iid weighted-Fibonacci theorem](https://github.com/eliottcassidy2000/math/commit/a60016288e12dc13f0a3444d7affb5b1b376ab88). It is about a single adjacent-OR mask on a stationary random row, not the two-mask error problem or an orbit of a fixed seed.

## The five-state decision tree

Use the OR mask to find a gap with input shape 001 [three free bits] 100 and no other OR zeros between the guard zeros. The free bits have no adjacent 00. Let a,b,c be the conditional probabilities of a 1 after the previous pairs 01,10,11. The conditional weights for the five possibilities are the following products, up to one common normalization:
 
| Free word | Weight |
|---|---:|
| 010 | A=(1−a)³b² |
| 011 or 110 | B=ac(1−c)b(1−a) each |
| 101 | C=a²b(1−c)² |
| 111 | D=ac³(1−c) |

These weights multiply the transitions from context 01 at the left up to the fixed 10 at the right. The last fixed zero beyond that contributes the same extra factor (1−b). Conditioned on the entire mask, choices in this interval cannot interact with other intervals: the likelihood for a memory-two chain factors across the fixed guards of length at least two.

Let T=A+2B+C+D. Querying the middle separates the singleton 101 (no more reads) from all four possible endpoint pairs (both endpoints then must be read). The cost numerator under normalization T is T+2(A+2B+D). Querying an endpoint gives a two-candidate branch of mass A+B, requiring one more read, and a three-candidate branch with weights C,B,D. In that branch the first continuation can isolate C or B, but not D. Isolate the heavier of C and B. The total numerator is T+(A+B)+2(C+B+D)−max(C,B).

Subtracting, starting in the middle is **strictly** optimal iff C>A+B; equality gives a tie, and otherwise the endpoints are optimal first moves. The strict regime exists with simple rational transition probabilities.

## Fully supported stationary witness

Take P(1|00)=P(1|10)=P(1|11)=1/3 and P(1|01)=2/3. The five weights, after multiplication by 3⁵, are 1,4,4,16,4 (A,B,B,C,D). Thus the conditional numerator is 55 in the middle and 66 at an endpoint, with T=29. The stationary pair distribution for (00,01,10,11) is (2,1,1,1)/5, checked directly on the four-state chain. The probability that a specified site begins the guarded gap is
$$
\pi_{00} P(1|00) (1-b)\,\frac{29}{3^5}
=\frac{116}{10935}.
$$
Each occurrence is counted at its unique first 00 guard edge. Switching its first read saves 11/29 of a query conditionally, and occurrences are disjoint on their free sites. Averaging over the stationary row gives the density gain 44/10935. All numbers arise by enumerating the five feasible strings and their complete first-query branches; no simulation or approximation is used.
